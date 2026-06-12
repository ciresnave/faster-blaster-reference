#include <blas_reference.h>
#include <float.h>
#include <math.h>

static void swap_rows_complex_double(double _Complex *a, int n, int row_a, int row_b) {
    if (row_a == row_b) {
        return;
    }
    for (int col = 0; col < n; ++col) {
        double _Complex tmp = a[(row_a * n) + col];
        a[(row_a * n) + col] = a[(row_b * n) + col];
        a[(row_b * n) + col] = tmp;
    }
}

static int compute_laein_vector_double(int want_right, int n, const double *h, int ldh, double wr, double wi,
                                       const double *init_vr, const double *init_vi, int use_init, double eps3,
                                       double smlnum, double _Complex *vector) {
    double _Complex a[n * n];
    int pivot_cols[n];
    unsigned char pivot_used[n];
    for (int i = 0; i < n; ++i) {
        pivot_used[i] = 0;
    }

    double _Complex shift = 0.0;
    __real__ shift = wr;
    __imag__ shift = wi;
    double scale = 0.0;
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            double value = want_right ? h[row + (col * ldh)] : h[col + (row * ldh)];
            double _Complex entry = value;
            if (row == col) {
                entry -= shift;
            }
            a[(row * n) + col] = entry;
            double abs_entry = cabs(entry);
            if (abs_entry > scale) {
                scale = abs_entry;
            }
        }
    }

    double tol = fmax(fmax(eps3 > 0.0 ? eps3 : DBL_EPSILON, smlnum > 0.0 ? smlnum : DBL_EPSILON), DBL_EPSILON * 8.0) *
                 fmax(1.0, scale);
    int rank = 0;
    for (int col = 0; col < n; ++col) {
        int pivot_row = rank;
        double pivot_abs = 0.0;
        for (int row = rank; row < n; ++row) {
            double candidate = cabs(a[(row * n) + col]);
            if (candidate > pivot_abs) {
                pivot_abs = candidate;
                pivot_row = row;
            }
        }
        if (pivot_abs <= tol) {
            continue;
        }
        swap_rows_complex_double(a, n, rank, pivot_row);
        pivot_cols[rank] = col;
        double _Complex pivot = a[(rank * n) + col];
        for (int row = rank + 1; row < n; ++row) {
            double _Complex factor = a[(row * n) + col] / pivot;
            a[(row * n) + col] = 0.0;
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
        double weakest_abs = cabs(a[pivot_cols[0]]);
        for (int i = 1; i < rank; ++i) {
            double candidate = cabs(a[(i * n) + pivot_cols[i]]);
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
        vector[i] = 0.0;
    }
    vector[free_col] = 1.0;
    for (int row = effective_rank - 1; row >= 0; --row) {
        int col = pivot_cols[row];
        double _Complex sum = 0.0;
        for (int k = col + 1; k < n; ++k) {
            sum += a[(row * n) + k] * vector[k];
        }
        double _Complex pivot = a[(row * n) + col];
        if (cabs(pivot) > tol) {
            vector[col] = -sum / pivot;
        }
    }

    double max_abs = 0.0;
    for (int i = 0; i < n; ++i) {
        double candidate = cabs(vector[i]);
        if (candidate > max_abs) {
            max_abs = candidate;
        }
    }
    if (max_abs <= tol) {
        for (int i = 0; i < n; ++i) {
            vector[i] = 0.0;
        }
        vector[0] = 1.0;
        max_abs = 1.0;
    }
    for (int i = 0; i < n; ++i) {
        vector[i] /= max_abs;
    }

    if (use_init && init_vr && init_vi) {
        double _Complex dot = 0.0;
        for (int i = 0; i < n; ++i) {
            double _Complex initial = 0.0;
            __real__ initial = init_vr[i];
            __imag__ initial = init_vi[i];
            dot += conj(vector[i]) * initial;
        }
        double dot_abs = cabs(dot);
        if (dot_abs > tol) {
            double _Complex phase = dot / dot_abs;
            for (int i = 0; i < n; ++i) {
                vector[i] *= phase;
            }
        }
    }

    return 0;
}

LAPACK_AUX FBR_EXPORT void dlaein_(int *rightv, int *noinit, int *n, double *h, int *ldh, double *wr, double *wi,
                                   double *vr, double *vi, double *b, int *ldb, double *work, double *eps3,
                                   double *smlnum, double *bignum, int *info) {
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

    double _Complex vector[*n];

    int status =
        compute_laein_vector_double(!rightv || *rightv != 0, *n, h, *ldh, wr ? *wr : 0.0, wi ? *wi : 0.0, vr, vi,
                                    noinit && !*noinit, eps3 ? *eps3 : 0.0, smlnum ? *smlnum : DBL_EPSILON, vector);
    *info = status;
    if (status == 0) {
        for (int i = 0; i < *n; ++i) {
            if (vr) {
                vr[i] = creal(vector[i]);
            }
            if (vi) {
                vi[i] = cimag(vector[i]);
            }
            if (work) {
                work[i] = 0.0;
            }
        }
        if (b) {
            int b_size = (*ldb) * (*n);
            for (int i = 0; i < b_size; ++i) {
                b[i] = 0.0;
            }
        }
    }
}
