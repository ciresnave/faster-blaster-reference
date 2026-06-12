#include <blas_reference.h>

/* Helper: index for packed upper triangle (column-major, i <= j) */
static inline int packed_idx_upper(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}

/* Helper: index for packed lower triangle (column-major, i >= j) */
static inline int packed_idx_lower(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

/* dsptrf - Real symmetric packed indefinite factorization (double precision) */
LAPACK_KERNEL FBR_EXPORT void dsptrf_(const char *uplo, const int *n, double *ap, int *ipiv, int *info) {
    int nn = *n;
    *info = 0;

    if (!uplo || (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }

    if (nn == 0) {
        return;
    }

    int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (upper) {
        /* Upper triangular: process from bottom-right to top-left */
        for (int k = nn - 1; k >= 0; k--) {
            /* Find pivot in column k, rows 0..k */
            int pivot = k;
            double pivot_val = fabs(ap[packed_idx_upper(k, k)]);

            for (int i = 0; i < k; i++) {
                double val = fabs(ap[packed_idx_upper(i, k)]);
                if (val > pivot_val) {
                    pivot_val = val;
                    pivot = i;
                }
            }

            ipiv[k] = (pivot >= k) ? (k + 1) : (pivot + 1);

            if (pivot_val == 0.0) {
                if (*info == 0)
                    *info = k + 1;
                continue;
            }

            /* Swap rows and columns in packed format if pivot != k */
            if (pivot != k) {
                for (int j = 0; j < pivot; j++) {
                    double temp = ap[packed_idx_upper(j, pivot)];
                    ap[packed_idx_upper(j, pivot)] = ap[packed_idx_upper(j, k)];
                    ap[packed_idx_upper(j, k)] = temp;
                }
                for (int j = pivot + 1; j < k; j++) {
                    double temp = ap[packed_idx_upper(pivot, j)];
                    ap[packed_idx_upper(pivot, j)] = ap[packed_idx_upper(j, k)];
                    ap[packed_idx_upper(j, k)] = temp;
                }
                double temp = ap[packed_idx_upper(pivot, pivot)];
                ap[packed_idx_upper(pivot, pivot)] = ap[packed_idx_upper(k, k)];
                ap[packed_idx_upper(k, k)] = temp;
            }

            /* Update the submatrix a[0..k-1, 0..k-1] */
            if (k > 0) {
                double d = ap[packed_idx_upper(k, k)];

                for (int i = 0; i < k; i++) {
                    double factor = ap[packed_idx_upper(i, k)] / d;
                    for (int j = 0; j < i; j++) {
                        ap[packed_idx_upper(j, i)] -= ap[packed_idx_upper(j, k)] * factor;
                    }
                    ap[packed_idx_upper(i, i)] -= ap[packed_idx_upper(i, k)] * factor;
                    ap[packed_idx_upper(i, k)] = factor;
                }
            }
        }
    } else {
        /* Lower triangular: process from top-left to bottom-right */
        for (int k = 0; k < nn; k++) {
            /* Find pivot in column k, rows k..nn-1 */
            int pivot = k;
            double pivot_val = fabs(ap[packed_idx_lower(k, k, nn)]);

            for (int i = k + 1; i < nn; i++) {
                double val = fabs(ap[packed_idx_lower(i, k, nn)]);
                if (val > pivot_val) {
                    pivot_val = val;
                    pivot = i;
                }
            }

            ipiv[k] = (pivot == k) ? (k + 1) : (pivot + 1);

            if (pivot_val == 0.0) {
                if (*info == 0)
                    *info = k + 1;
                continue;
            }

            /* Swap rows and columns if pivot != k */
            if (pivot != k) {
                for (int j = 0; j < k; j++) {
                    double temp = ap[packed_idx_lower(pivot, j, nn)];
                    ap[packed_idx_lower(pivot, j, nn)] = ap[packed_idx_lower(k, j, nn)];
                    ap[packed_idx_lower(k, j, nn)] = temp;
                }
                for (int j = k + 1; j < pivot; j++) {
                    double temp = ap[packed_idx_lower(pivot, j, nn)];
                    ap[packed_idx_lower(pivot, j, nn)] = ap[packed_idx_lower(j, k, nn)];
                    ap[packed_idx_lower(j, k, nn)] = temp;
                }
                double temp = ap[packed_idx_lower(pivot, pivot, nn)];
                ap[packed_idx_lower(pivot, pivot, nn)] = ap[packed_idx_lower(k, k, nn)];
                ap[packed_idx_lower(k, k, nn)] = temp;
            }

            /* Update the submatrix a[k+1..nn-1, k+1..nn-1] */
            if (k < nn - 1) {
                double d = ap[packed_idx_lower(k, k, nn)];

                for (int i = k + 1; i < nn; i++) {
                    double factor = ap[packed_idx_lower(i, k, nn)] / d;
                    for (int j = k + 1; j < i; j++) {
                        ap[packed_idx_lower(i, j, nn)] -= ap[packed_idx_lower(j, k, nn)] * factor;
                    }
                    ap[packed_idx_lower(i, i, nn)] -= ap[packed_idx_lower(i, k, nn)] * factor;
                    ap[packed_idx_lower(i, k, nn)] = factor;
                }
            }
        }
    }
}
