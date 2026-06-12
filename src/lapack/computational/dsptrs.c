/**
 * @file dsptrs.c
 * @brief Reference implementation of DSPTRS (Solve symmetric packed system using LDL factorization)
 *
 * Solves A*X = B where A is stored in packed symmetric form (AP) and
 * has been factored by DSPTRF_ (LDL^T or UDU^T with row pivoting).
 */
#include <blas_reference.h>

/* Packed index helpers — must match dsptrf_ convention */
static inline int sptrs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
} /* upper i<=j */
static inline int sptrs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
} /* lower */

LAPACK_KERNEL FBR_EXPORT void dsptrs_(char *uplo, int *n, int *nrhs, double *ap,
                           int *ipiv, double *b, int *ldb, int *info)
{
    int nn;
    int nrhs_val;
    int ldb_val;
    int is_upper;

    if (!uplo || !n || !nrhs || !ldb || !info) {
        return;
    }

    *info = 0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }

    nn = *n;
    nrhs_val = *nrhs;
    ldb_val = *ldb;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < (nn > 0 ? nn : 1)) {
        *info = -7;
        return;
    }
    if (nn == 0 || nrhs_val == 0) {
        return;
    }

    is_upper = (*uplo == 'U' || *uplo == 'u');

    for (int j = 0; j < nn; ++j) {
        const double diagonal = is_upper ? ap[sptrs_pu(j, j)] : ap[sptrs_pl(j, j, nn)];

        if (diagonal == 0.0) {
            *info = j + 1;
            return;
        }
    }

    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        double *bv = b + (rhs * ldb_val);

        if (is_upper) {
            /* Apply P (permutations from DSPTRF upper: k = n-1 downto 0) */
            for (int k = nn - 1; k >= 0; k--) {
                int piv = ipiv[k] - 1;
                if (piv != k) { double t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Backward sub with U (solve U*y = b) */
            for (int j = nn - 1; j >= 0; j--) {
                for (int i = 0; i < j; i++) {
                    bv[i] -= ap[sptrs_pu(i, j)] * bv[j];
                }
            }
            /* Diagonal solve: D */
            for (int j = 0; j < nn; j++) {
                bv[j] /= ap[sptrs_pu(j, j)];
            }
            /* Forward sub with U^T (solve U^T*x = z) */
            for (int j = 0; j < nn; j++) {
                for (int i = j + 1; i < nn; i++) {
                    bv[i] -= ap[sptrs_pu(j, i)] * bv[j];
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

