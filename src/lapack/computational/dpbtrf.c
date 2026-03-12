#include <blas_reference.h>

/* DPBTRF_ - Cholesky factorization of double-precision symmetric positive-definite banded matrix */
/* Band storage: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd (lower triangular form) */
LAPACK_KERNEL FBR_EXPORT void dpbtrf_(const char *uplo, const int *n, const int *kd,
    double *ab, const int *ldab, int *info) {
    int n_val = *n, kd_val = *kd, ldab_val = *ldab;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');
    *info = 0;
    if (n_val < 0) { *info = -2; return; }
    if (kd_val < 0) { *info = -3; return; }
    if (n_val == 0) return;

    if (is_lower) {
        /* Lower triangular: AB[k + j*ldab] = A[j+k, j] for k=0,...,kd */
        for (int j = 0; j < n_val; j++) {
            int km = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            /* Diagonal update: ajj -= sum_{k<j, j-k<=kd} L[j,k]^2 */
            double ajj = ab[0 + j*ldab_val];
            for (int kk = (j-kd_val > 0) ? j-kd_val : 0; kk < j; kk++) {
                double ljk = ab[(j-kk) + kk*ldab_val];
                ajj -= ljk * ljk;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            ab[0 + j*ldab_val] = (double)sqrt(ajj);
            /* Scale subcolumn */
            double inv = (double)1 / ab[0 + j*ldab_val];
            for (int k = 1; k <= km; k++) ab[k + j*ldab_val] *= inv;
            /* Update trailing entries */
            for (int i2 = 1; i2 <= km; i2++) {
                double lji2 = ab[i2 + j*ldab_val];
                for (int i1 = i2; i1 <= km; i1++) {
                    ab[(i1-i2) + (j+i2)*ldab_val] -= ab[i1 + j*ldab_val] * lji2;
                }
            }
        }
    } else {
        /* Upper triangular: AB[kd-k + j*ldab] = A[j-k, j] for k=0,...,kd */
        for (int j = 0; j < n_val; j++) {
            int km = (kd_val < j) ? kd_val : j;
            /* Diagonal update: ajj -= sum_{k>0, k<=kd} U[j-k,j]^2 */
            double ajj = ab[kd_val + j*ldab_val];
            for (int k = 1; k <= km; k++) {
                double ukj = ab[(kd_val-k) + j*ldab_val];
                ajj -= ukj * ukj;
            }
            if (ajj <= (double)0) { *info = j+1; return; }
            ab[kd_val + j*ldab_val] = (double)sqrt(ajj);
            /* Scale superrow */
            double inv = (double)1 / ab[kd_val + j*ldab_val];
            /* Update columns j+1..j+km using U[j,j+k] / ujj = ab[kd-k + (j+k)*ldab] */
            for (int k = 1; k <= (kd_val < n_val-1-j ? kd_val : n_val-1-j); k++) {
                ab[(kd_val-k) + (j+k)*ldab_val] *= inv;
            }
            /* Update trailing submatrix */
            int km2 = (kd_val < n_val-1-j) ? kd_val : n_val-1-j;
            for (int k1 = 1; k1 <= km2; k1++) {
                double uj_k1 = ab[(kd_val-k1) + (j+k1)*ldab_val]; /* U[j,j+k1] */
                for (int k2 = k1; k2 <= km2; k2++) {
                    ab[(kd_val-(k2-k1)) + (j+k1)*ldab_val] -= ab[(kd_val-k2) + (j+k2)*ldab_val] * uj_k1;
                }
            }
        }
    }
}

FBR_EXPORT void dpbtrf(const char *uplo, const int *n, const int *kd,
    double *ab, const int *ldab, int *info) {
    dpbtrf_(uplo, n, kd, ab, ldab, info);
}
