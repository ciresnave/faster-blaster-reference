/**
 * @file ssptrs.c
 * @brief Reference implementation of SSPTRS (Float symmetric packed system solve)
 */
#include <blas_reference.h>

static inline int ssptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int ssptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void ssptrs_(char *uplo, int *n, int *nrhs, float *ap,
                           int *ipiv, float *b, int *ldb, int *info)
{
    int nn = *n;
    int nrhs_val = *nrhs;
    int ldb_val  = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        float *bv = b + rhs * ldb_val;

        if (is_upper) {
            for (int k = nn - 1; k >= 0; k--) {
                int piv = ipiv[k] - 1;
                if (piv != k) { float t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Backward sub with U (solve U*y = b) */
            for (int j = nn - 1; j >= 0; j--) {
                for (int i = 0; i < j; i++) {
                    bv[i] -= ap[ssptrs_pu(i, j)] * bv[j];
                }
            }
            /* Diagonal solve: D */
            for (int j = 0; j < nn; j++) {
                bv[j] /= ap[ssptrs_pu(j, j)];
            }
            /* Forward sub with U^T (solve U^T*x = z) */
            for (int j = 0; j < nn; j++) {
                for (int i = j + 1; i < nn; i++) {
                    bv[i] -= ap[ssptrs_pu(j, i)] * bv[j];
                }
            }
            for (int k = 0; k < nn; k++) {
                int piv = ipiv[k] - 1;
                if (piv != k) { float t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        } else {
            for (int k = 0; k < nn; k++) {
                int piv = ipiv[k] - 1;
                if (piv != k) { float t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            for (int k = 0; k < nn; k++) {
                for (int i = k + 1; i < nn; i++) {
                    bv[i] -= ap[ssptrs_pl(i, k, nn)] * bv[k];
                }
            }
            for (int k = 0; k < nn; k++) {
                bv[k] /= ap[ssptrs_pl(k, k, nn)];
            }
            for (int k = nn - 1; k >= 0; k--) {
                for (int i = k + 1; i < nn; i++) {
                    bv[k] -= ap[ssptrs_pl(i, k, nn)] * bv[i];
                }
            }
            for (int k = nn - 1; k >= 0; k--) {
                int piv = ipiv[k] - 1;
                if (piv != k) { float t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        }
    }
}

