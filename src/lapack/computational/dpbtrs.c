#include <blas_reference.h>

/* DPBTRS_ - Solve using dpbtrf_ factorization (symmetric positive-definite banded) */
LAPACK_KERNEL FBR_EXPORT void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
    const double *ab, const int *ldab, double *b, const int *ldb, int *info) {
    int n_val = *n, kd_val = *kd, nrhs_val = *nrhs, ldab_val = *ldab, ldb_val = *ldb;
    *info = 0;
    if (!uplo || (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) { *info = -2; return; }
    if (kd_val < 0) { *info = -3; return; }
    if (nrhs_val < 0) { *info = -4; return; }
    if (ldab_val < kd_val + 1) {
        *info = -6;
        return;
    }
    if (ldb_val < (n_val > 1 ? n_val : 1)) {
        *info = -8;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) return;

    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');

    if (is_lower) {
        /* Solve L*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                bj[k] /= ab[0 + k*ldab_val];  /* diagonal */
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {
                    bj[k+i] -= ab[i + k*ldab_val] * bj[k];
                }
            }
        }
        /* Solve L^T*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                int km = (kd_val < n_val-1-k) ? kd_val : n_val-1-k;
                for (int i = 1; i <= km; i++) {
                    bj[k] -= ab[i + k*ldab_val] * bj[k+i];
                }
                bj[k] /= ab[0 + k*ldab_val];
            }
        }
    } else {
        /* Solve U^T*Y = B */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = 0; k < n_val; k++) {
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {
                    bj[k] -= ab[(kd_val-i) + k*ldab_val] * bj[k-i];
                }
                bj[k] /= ab[kd_val + k*ldab_val];
            }
        }
        /* Solve U*X = Y */
        for (int j = 0; j < nrhs_val; j++) {
            double *bj = &b[j*ldb_val];
            for (int k = n_val-1; k >= 0; k--) {
                bj[k] /= ab[kd_val + k*ldab_val];
                int km = (kd_val < k) ? kd_val : k;
                for (int i = 1; i <= km; i++) {
                    bj[k-i] -= ab[(kd_val-i) + k*ldab_val] * bj[k];
                }
            }
        }
    }
}

