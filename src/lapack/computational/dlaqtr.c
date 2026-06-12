#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>

static double fb_dlaqtr_b_entry(int row, int col, const double *b, double w) {
    if (row == 0) {
        return b[col];
    }

    return (row == col) ? w : 0.0;
}

static double fb_dlaqtr_b_entry_transposed(int row, int col, const double *b, double w) {
    return fb_dlaqtr_b_entry(col, row, b, w);
}

static void fb_dlaqtr_swap_rows(double *matrix, double *rhs, int nsys, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }

    for (int col = 0; col < nsys; ++col) {
        double tmp = matrix[(row_a * nsys) + col];

        matrix[(row_a * nsys) + col] = matrix[(row_b * nsys) + col];
        matrix[(row_b * nsys) + col] = tmp;
    }

    {
        double tmp = rhs[row_a];

        rhs[row_a] = rhs[row_b];
        rhs[row_b] = tmp;
    }
}

static int fb_dlaqtr_solve_system(int nsys, double *matrix, double *rhs, double smin) {
    int info = 0;

    for (int pivot_col = 0; pivot_col < nsys; ++pivot_col) {
        int pivot_row = pivot_col;
        double pivot_abs = fabs(matrix[(pivot_col * nsys) + pivot_col]);

        for (int row = pivot_col + 1; row < nsys; ++row) {
            double candidate_abs = fabs(matrix[(row * nsys) + pivot_col]);

            if (candidate_abs > pivot_abs) {
                pivot_abs = candidate_abs;
                pivot_row = row;
            }
        }

        fb_dlaqtr_swap_rows(matrix, rhs, nsys, pivot_col, pivot_row);

        {
            double pivot = matrix[(pivot_col * nsys) + pivot_col];

            if (fabs(pivot) < smin) {
                pivot = copysign(smin, (pivot == 0.0) ? 1.0 : pivot);
                matrix[(pivot_col * nsys) + pivot_col] = pivot;
                if (info == 0) {
                    info = 1;
                }
            }

            for (int row = pivot_col + 1; row < nsys; ++row) {
                double factor = matrix[(row * nsys) + pivot_col] / pivot;

                if (factor == 0.0) {
                    continue;
                }

                matrix[(row * nsys) + pivot_col] = 0.0;
                for (int col = pivot_col + 1; col < nsys; ++col) {
                    matrix[(row * nsys) + col] -= factor * matrix[(pivot_col * nsys) + col];
                }
                rhs[row] -= factor * rhs[pivot_col];
            }
        }
    }

    for (int row = nsys - 1; row >= 0; --row) {
        double pivot = matrix[(row * nsys) + row];
        double sum = rhs[row];

        if (fabs(pivot) < smin) {
            pivot = copysign(smin, (pivot == 0.0) ? 1.0 : pivot);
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

LAPACK_KERNEL FBR_EXPORT void dlaqtr_(const int *ltran, const int *lreal, const int *n, const double *t, const int *ldt,
                                      const double *b, const double *w, double *scale, double *x, double *work,
                                      int *info) {
    int n_value;
    int ldt_value;
    int transpose;
    int real_system;
    int system_size;
    double max_entry = 1.0;
    double smin;
    double *matrix;
    double *rhs;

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
    *scale = 1.0;

    if (n_value <= 0) {
        if (work != NULL) {
            for (int i = 0; i < ((n_value > 0) ? n_value : 1); ++i) {
                work[i] = 0.0;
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
            double entry = fabs(t[row + (col * ldt_value)]);

            if (entry > max_entry) {
                max_entry = entry;
            }
        }
    }

    if (!real_system) {
        for (int i = 0; i < n_value; ++i) {
            double entry = fabs(b[i]);

            if (entry > max_entry) {
                max_entry = entry;
            }
        }

        if (fabs(*w) > max_entry) {
            max_entry = fabs(*w);
        }
    }

    smin = fmax(DBL_MIN, DBL_EPSILON * max_entry);
    matrix = (double *)calloc((size_t)system_size * (size_t)system_size, sizeof(double));
    rhs = (double *)malloc((size_t)system_size * sizeof(double));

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
                double t_entry = transpose ? t[col + (row * ldt_value)] : t[row + (col * ldt_value)];
                double b_entry =
                    transpose ? fb_dlaqtr_b_entry_transposed(row, col, b, *w) : fb_dlaqtr_b_entry(row, col, b, *w);

                matrix[(row * system_size) + col] = t_entry;
                matrix[(row * system_size) + (col + n_value)] = -b_entry;
                matrix[((row + n_value) * system_size) + col] = b_entry;
                matrix[((row + n_value) * system_size) + (col + n_value)] = t_entry;
            }
        }
    }

    if (work != NULL) {
        for (int i = 0; i < n_value; ++i) {
            work[i] = 0.0;
        }
    }

    *info = fb_dlaqtr_solve_system(system_size, matrix, rhs, smin);

    for (int i = 0; i < system_size; ++i) {
        x[i] = rhs[i];
    }

    free(matrix);
    free(rhs);
}
