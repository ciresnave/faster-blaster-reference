/**
 * @file dsptrs.c
 * @brief Reference implementation of DSPTRS (Solve symmetric packed system using LDL factorization)
 *
 * Solves A*X = B where A is stored in packed symmetric form (AP) and
 * has been factored by DSPTRF_ (LDL^T or UDU^T with row pivoting).
 */
#include <blas_reference.h>

/* Packed index helpers — must match dsptrf_ convention */
static inline int sptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }  /* upper i<=j */
static inline int sptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; } /* lower */

LAPACK_KERNEL FBR_EXPORT void dsptrs_(char *uplo, int *n, int *nrhs, double *ap,
                           int *ipiv, double *b, int *ldb, int *info)
{
    int nn = *n;
    int nrhs_val = *nrhs;
    int ldb_val  = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        double *bv = b + rhs * ldb_val;

        if (is_upper) {
            /* Apply P (permutations from DSPTRF upper: k = n-1 downto 0) */
            for (int k = nn - 1; k >= 0; k--) {
                int piv = ipiv[k] - 1;
                if (piv != k) { double t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Forward sub with U^T (unit lower tri; U^T[i,j] = U[j,i] = AP[PU(j,i)]) */
            for (int j = 0; j < nn; j++) {
                for (int i = j + 1; i < nn; i++) {
                    bv[i] -= ap[sptrs_pu(j, i)] * bv[j];
                }
            }
            /* Diagonal solve: D */
            for (int j = 0; j < nn; j++) {
                bv[j] /= ap[sptrs_pu(j, j)];
            }
            /* Backward sub with U (unit upper tri; U[i,j] = AP[PU(i,j)]) */
            for (int j = nn - 1; j >= 0; j--) {
                for (int i = 0; i < j; i++) {
                    bv[i] -= ap[sptrs_pu(i, j)] * bv[j];
                }
            }
            /* Apply P^T (reverse permutations: k = 0 to n-1) */
            for (int k = 0; k < nn; k++) {
                int piv = ipiv[k] - 1;
                if (piv != k) { double t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        } else {
            /* Lower case: forward permutation k=0..n-1 (as in DSPTRF lower) */
            for (int k = 0; k < nn; k++) {
                int piv = ipiv[k] - 1;
                if (piv != k) { double t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Forward sub with L (unit lower tri; L[i,k] = AP[PL(i,k)] for i>k) */
            for (int k = 0; k < nn; k++) {
                for (int i = k + 1; i < nn; i++) {
                    bv[i] -= ap[sptrs_pl(i, k, nn)] * bv[k];
                }
            }
            /* Diagonal solve */
            for (int k = 0; k < nn; k++) {
                bv[k] /= ap[sptrs_pl(k, k, nn)];
            }
            /* Backward sub with L^T (L^T[k,i] = L[i,k] = AP[PL(i,k)]) */
            for (int k = nn - 1; k >= 0; k--) {
                for (int i = k + 1; i < nn; i++) {
                    bv[k] -= ap[sptrs_pl(i, k, nn)] * bv[i];
                }
            }
            /* Reverse permutation: k = n-1 downto 0 */
            for (int k = nn - 1; k >= 0; k--) {
                int piv = ipiv[k] - 1;
                if (piv != k) { double t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        }
    }
}

