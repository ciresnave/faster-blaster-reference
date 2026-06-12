#include <blas_reference.h>
#include <float.h>
#include <math.h>

static void swap_rows_complex_float(float _Complex *a, int n, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }
    for (int col = 0; col < n; ++col) {
        float _Complex tmp = a[(row_a * n) + col];
        a[(row_a * n) + col] = a[(row_b * n) + col];
        a[(row_b * n) + col] = tmp;
    }
}

static int compute_laein_vector_float(int want_right, int n, const float *h, int ldh, float wr, float wi,
                                      const float *init_vr, const float *init_vi, int use_init, float eps3,
                                      float smlnum, float _Complex *vector) {
    float _Complex a[n * n];
    int pivot_cols[n];
    unsigned char pivot_used[n];
    for (int i = 0; i < n; ++i) {
        pivot_used[i] = 0;
    }

    float _Complex shift = 0.0F;
    __real__ shift = wr;
    __imag__ shift = wi;
    float scale = 0.0F;
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            float value = want_right ? h[row + (col * ldh)] : h[col + (row * ldh)];
            float _Complex entry = value;
            if (row == col) {
                entry -= shift;
            }
            a[(row * n) + col] = entry;
            float abs_entry = cabsf(entry);
            if (abs_entry > scale) {
                scale = abs_entry;
            }
        }
    }

    float tol =
        fmaxf(fmaxf(eps3 > 0.0F ? eps3 : FLT_EPSILON, smlnum > 0.0F ? smlnum : FLT_EPSILON), FLT_EPSILON * 8.0F) *
        fmaxf(1.0F, scale);
    int rank = 0;
    for (int col = 0; col < n; ++col) {
        int pivot_row = rank;
        float pivot_abs = 0.0F;
        for (int row = rank; row < n; ++row) {
            float candidate = cabsf(a[(row * n) + col]);
            if (candidate > pivot_abs) {
                pivot_abs = candidate;
                pivot_row = row;
            }
        }
        if (pivot_abs <= tol) {
            continue;
        }
        swap_rows_complex_float(a, n, rank, pivot_row);
        pivot_cols[rank] = col;
        float _Complex pivot = a[(rank * n) + col];
        for (int row = rank + 1; row < n; ++row) {
            float _Complex factor = a[(row * n) + col] / pivot;
            a[(row * n) + col] = 0.0F;
            for (int k = col + 1; k < n; ++k) {
                a[(row * n) + k] -= factor * a[(rank * n) + k];
            }
        }
        ++rank;
    }

    int effective_rank = rank;
    int free_col = n - 1;
    if (rank < n) {
        for (int i = 0; i < rank; ++i) {
            pivot_used[pivot_cols[i]] = 1;
        }
        while (free_col > 0 && pivot_used[free_col]) {
            --free_col;
        }
    } else {
        int weakest = 0;
        float weakest_abs = cabsf(a[pivot_cols[0]]);
        for (int i = 1; i < rank; ++i) {
            float candidate = cabsf(a[(i * n) + pivot_cols[i]]);
            if (candidate < weakest_abs) {
                weakest = i;
                weakest_abs = candidate;
            }
        }
        free_col = pivot_cols[weakest];
        for (int i = weakest; i < rank - 1; ++i) {
            pivot_cols[i] = pivot_cols[i + 1];
        }
        effective_rank = rank - 1;
    }

    for (int i = 0; i < n; ++i) {
        vector[i] = 0.0F;
    }
    vector[free_col] = 1.0F;
    for (int row = effective_rank - 1; row >= 0; --row) {
        int col = pivot_cols[row];
        float _Complex sum = 0.0F;
        for (int k = col + 1; k < n; ++k) {
            sum += a[(row * n) + k] * vector[k];
        }
        float _Complex pivot = a[(row * n) + col];
        if (cabsf(pivot) > tol) {
            vector[col] = -sum / pivot;
        }
    }

    float max_abs = 0.0F;
    for (int i = 0; i < n; ++i) {
        float candidate = cabsf(vector[i]);
        if (candidate > max_abs) {
            max_abs = candidate;
        }
    }
    if (max_abs <= tol) {
        for (int i = 0; i < n; ++i) {
            vector[i] = 0.0F;
        }
        vector[0] = 1.0F;
        max_abs = 1.0F;
    }
    for (int i = 0; i < n; ++i) {
        vector[i] /= max_abs;
    }

    if (use_init && init_vr && init_vi) {
        float _Complex dot = 0.0F;
        for (int i = 0; i < n; ++i) {
            float _Complex initial = 0.0F;
            __real__ initial = init_vr[i];
            __imag__ initial = init_vi[i];
            dot += conjf(vector[i]) * initial;
        }
        float dot_abs = cabsf(dot);
        if (dot_abs > tol) {
            float _Complex phase = dot / dot_abs;
            for (int i = 0; i < n; ++i) {
                vector[i] *= phase;
            }
        }
    }

    return 0;
}

LAPACK_AUX FBR_EXPORT void slaein_(int *rightv, int *noinit, int *n, float *h, int *ldh, float *wr, float *wi,
                                   float *vr, float *vi, float *b, int *ldb, float *work, float *eps3, float *smlnum,
                                   float *bignum, int *info) {
    (void)bignum;
    if (!info) {
        return;
    }
    *info = 0;
    if (!n || *n < 0) {
        *info = -3;
        return;
    }
    if (!ldh || *ldh < (*n > 0 ? *n : 1)) {
        *info = -5;
        return;
    }
    if (!ldb || *ldb < (*n > 0 ? *n : 1)) {
        *info = -11;
        return;
    }
    if (*n == 0) {
        return;
    }

    float _Complex vector[*n];

    int status =
        compute_laein_vector_float(!rightv || *rightv != 0, *n, h, *ldh, wr ? *wr : 0.0F, wi ? *wi : 0.0F, vr, vi,
                                   noinit && !*noinit, eps3 ? *eps3 : 0.0F, smlnum ? *smlnum : FLT_EPSILON, vector);
    *info = status;
    if (status == 0) {
        for (int i = 0; i < *n; ++i) {
            if (vr) {
                vr[i] = crealf(vector[i]);
            }
            if (vi) {
                vi[i] = cimagf(vector[i]);
            }
            if (work) {
                work[i] = 0.0F;
            }
        }
        if (b) {
            int b_size = (*ldb) * (*n);
            for (int i = 0; i < b_size; ++i) {
                b[i] = 0.0F;
            }
        }
    }
}
