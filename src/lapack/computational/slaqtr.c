#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>

static float fb_slaqtr_b_entry(int row, int col, const float *b, float w) {
    if (row == 0) {
        return b[col];
    }

    return (row == col) ? w : 0.0F;
}

static float fb_slaqtr_b_entry_transposed(int row, int col, const float *b, float w) {
    return fb_slaqtr_b_entry(col, row, b, w);
}

static void fb_slaqtr_swap_rows(float *matrix, float *rhs, int nsys, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }

    for (int col = 0; col < nsys; ++col) {
        float tmp = matrix[(row_a * nsys) + col];

        matrix[(row_a * nsys) + col] = matrix[(row_b * nsys) + col];
        matrix[(row_b * nsys) + col] = tmp;
    }

    {
        float tmp = rhs[row_a];

        rhs[row_a] = rhs[row_b];
        rhs[row_b] = tmp;
    }
}

static int fb_slaqtr_solve_system(int nsys, float *matrix, float *rhs, float smin) {
    int info = 0;

    for (int pivot_col = 0; pivot_col < nsys; ++pivot_col) {
        int pivot_row = pivot_col;
        float pivot_abs = fabsf(matrix[(pivot_col * nsys) + pivot_col]);

        for (int row = pivot_col + 1; row < nsys; ++row) {
            float candidate_abs = fabsf(matrix[(row * nsys) + pivot_col]);

            if (candidate_abs > pivot_abs) {
                pivot_abs = candidate_abs;
                pivot_row = row;
            }
        }

        fb_slaqtr_swap_rows(matrix, rhs, nsys, pivot_col, pivot_row);

        {
            float pivot = matrix[(pivot_col * nsys) + pivot_col];

            if (fabsf(pivot) < smin) {
                pivot = copysignf(smin, (pivot == 0.0F) ? 1.0F : pivot);
                matrix[(pivot_col * nsys) + pivot_col] = pivot;
                if (info == 0) {
                    info = 1;
                }
            }

            for (int row = pivot_col + 1; row < nsys; ++row) {
                float factor = matrix[(row * nsys) + pivot_col] / pivot;

                if (factor == 0.0F) {
                    continue;
                }

                matrix[(row * nsys) + pivot_col] = 0.0F;
                for (int col = pivot_col + 1; col < nsys; ++col) {
                    matrix[(row * nsys) + col] -= factor * matrix[(pivot_col * nsys) + col];
                }
                rhs[row] -= factor * rhs[pivot_col];
            }
        }
    }

    for (int row = nsys - 1; row >= 0; --row) {
        float pivot = matrix[(row * nsys) + row];
        float sum = rhs[row];

        if (fabsf(pivot) < smin) {
            pivot = copysignf(smin, (pivot == 0.0F) ? 1.0F : pivot);
            matrix[(row * nsys) + row] = pivot;
            if (info == 0) {
                info = 1;
            }
        }

        for (int col = row + 1; col < nsys; ++col) {
            sum -= matrix[(row * nsys) + col] * rhs[col];
        }

        rhs[row] = sum / pivot;
    }

    return info;
}

LAPACK_KERNEL FBR_EXPORT void slaqtr_(const int *ltran, const int *lreal, const int *n, const float *t, const int *ldt,
                                      const float *b, const float *w, float *scale, float *x, float *work, int *info) {
    int n_value;
    int ldt_value;
    int transpose;
    int real_system;
    int system_size;
    float max_entry = 1.0F;
    float smin;
    float *matrix;
    float *rhs;

    if (info == NULL) {
        return;
    }

    *info = 0;

    if (ltran == NULL || lreal == NULL || n == NULL || t == NULL || ldt == NULL || scale == NULL || x == NULL) {
        *info = 1;
        return;
    }

    n_value = *n;
    ldt_value = *ldt;
    transpose = (*ltran != 0);
    real_system = (*lreal != 0);
    *scale = 1.0F;

    if (n_value <= 0) {
        if (work != NULL) {
            for (int i = 0; i < ((n_value > 0) ? n_value : 1); ++i) {
                work[i] = 0.0F;
            }
        }
        return;
    }

    if (ldt_value < n_value || (!real_system && (b == NULL || w == NULL))) {
        *info = 1;
        return;
    }

    system_size = real_system ? n_value : (2 * n_value);

    for (int col = 0; col < n_value; ++col) {
        for (int row = 0; row < n_value; ++row) {
            float entry = fabsf(t[row + (col * ldt_value)]);

            if (entry > max_entry) {
                max_entry = entry;
            }
        }
    }

    if (!real_system) {
        for (int i = 0; i < n_value; ++i) {
            float entry = fabsf(b[i]);

            if (entry > max_entry) {
                max_entry = entry;
            }
        }

        if (fabsf(*w) > max_entry) {
            max_entry = fabsf(*w);
        }
    }

    smin = fmaxf(FLT_MIN, FLT_EPSILON * max_entry);
    matrix = (float *)calloc((size_t)system_size * (size_t)system_size, sizeof(float));
    rhs = (float *)malloc((size_t)system_size * sizeof(float));

    if (matrix == NULL || rhs == NULL) {
        free(matrix);
        free(rhs);
        *info = 2;
        return;
    }

    if (real_system) {
        for (int row = 0; row < n_value; ++row) {
            rhs[row] = x[row];
            for (int col = 0; col < n_value; ++col) {
                matrix[(row * system_size) + col] = transpose ? t[col + (row * ldt_value)] : t[row + (col * ldt_value)];
            }
        }
    } else {
        for (int row = 0; row < n_value; ++row) {
            rhs[row] = x[row];
            rhs[row + n_value] = x[row + n_value];

            for (int col = 0; col < n_value; ++col) {
                float t_entry = transpose ? t[col + (row * ldt_value)] : t[row + (col * ldt_value)];
                float b_entry =
                    transpose ? fb_slaqtr_b_entry_transposed(row, col, b, *w) : fb_slaqtr_b_entry(row, col, b, *w);

                matrix[(row * system_size) + col] = t_entry;
                matrix[(row * system_size) + (col + n_value)] = -b_entry;
                matrix[((row + n_value) * system_size) + col] = b_entry;
                matrix[((row + n_value) * system_size) + (col + n_value)] = t_entry;
            }
        }
    }

    if (work != NULL) {
        for (int i = 0; i < n_value; ++i) {
            work[i] = 0.0F;
        }
    }

    *info = fb_slaqtr_solve_system(system_size, matrix, rhs, smin);

    for (int i = 0; i < system_size; ++i) {
        x[i] = rhs[i];
    }

    free(matrix);
    free(rhs);
}
