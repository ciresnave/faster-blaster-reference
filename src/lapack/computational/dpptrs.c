#include <blas_reference.h>

/* DPPTRS_ - Solve using dpptrf_ factorization (symmetric positive-definite packed) */
LAPACK_KERNEL FBR_EXPORT void dpptrs_(const char *uplo, const int *n, const int *nrhs,
    const double *ap, double *b, const int *ldb, int *info) {
    if (!n || !nrhs || !ldb || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    int n_val = *n;
    int nrhs_val = *nrhs;
    int ldb_val = *ldb;
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < ((n_val > 1) ? n_val : 1)) {
        *info = -6;
        return;
    }
    if (n_val == 0 || nrhs_val == 0 || !ap || !b) {
        return;
    }

    int is_lower = (*uplo == 'L' || *uplo == 'l');

    for (int k = 0; k < n_val; ++k) {
        const int diag_index = is_lower ? (k * (2 * n_val - k + 1) / 2) : (k * (k + 1) / 2 + k);

        if (ap[diag_index] == 0.0) {
            *info = k + 1;
            return;
        }
    }

    if (!is_lower) {
        /* AP[j*(j+1)/2 + i] = U[i,j] for i<=j */
        /* Solve U^T * Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                bj[k] /= ap[k*(k+1)/2 + k];
                for (int i = k+1; i < n_val; i++) {
                    bj[i] -= ap[i*(i+1)/2 + k] * bj[k];
                }
            }
        }
        /* Solve U * X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                for (int i = k+1; i < n_val; i++) {
                    bj[k] -= ap[i*(i+1)/2 + k] * bj[i];
                }
                bj[k] /= ap[k*(k+1)/2 + k];
            }
        }
    } else {
        /* AP[k*(2n-k+1)/2 + (i-k)] = L[i,k] for i>=k (column-major lower packed) */
        /* Solve L * Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                int kstart = k * (2 * n_val - k + 1) / 2;
                bj[k] /= ap[kstart];
                for (int i = k+1; i < n_val; i++) {
                    bj[i] -= ap[kstart + (i-k)] * bj[k];
                }
            }
        }
        /* Solve L^T * X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                int kstart = k * (2 * n_val - k + 1) / 2;
                for (int i = k+1; i < n_val; i++) {
                    bj[k] -= ap[kstart + (i-k)] * bj[i];
                }
                bj[k] /= ap[kstart];
            }
        }
    }
}
