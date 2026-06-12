/**
 * @file csptrs.c
 * @brief Reference implementation of CSPTRS (Complex float symmetric packed system solve)
 */
#include <blas_reference.h>

static inline int csptrs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}
static inline int csptrs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

LAPACK_KERNEL FBR_EXPORT void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap,
                            int *ipiv, float _Complex *b, int *ldb, int *info)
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
        const float _Complex diagonal = is_upper ? ap[csptrs_pu(j, j)] : ap[csptrs_pl(j, j, nn)];

        if (diagonal == 0.0F) {
            *info = j + 1;
            return;
        }
    }

    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        float _Complex *bv = b + (ptrdiff_t)rhs * ldb_val;
        if (is_upper) {
            /* Apply P: k from n-1 down to 0 */
            for (int k = nn - 1; k >= 0; k--) {
                int piv = (int)(((unsigned int)ipiv[k] - 1u) & 0x7fffffffu);
                if (ipiv[k] < 0) piv = -ipiv[k] - 1;
                else piv = ipiv[k] - 1;
                if (piv != k) { float _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Backward sub with U (solve U*y = b) */
            for (int j = nn - 1; j >= 0; j--)
                for (int i = 0; i < j; i++)
                    bv[i] -= ap[csptrs_pu(i, j)] * bv[j];
            /* Diagonal solve D */
            for (int j = 0; j < nn; j++)
                bv[j] /= ap[csptrs_pu(j, j)];
            /* Forward sub with U^T (solve U^T*x = z) */
            for (int j = 0; j < nn; j++)
                for (int i = j + 1; i < nn; i++)
                    bv[i] -= ap[csptrs_pu(j, i)] * bv[j];
            /* Apply P^T: k from 0 to n-1 */
            for (int k = 0; k < nn; k++) {
                int piv;
                if (ipiv[k] < 0) piv = -ipiv[k] - 1;
                else piv = ipiv[k] - 1;
                if (piv != k) { float _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        } else {
            /* Apply P: k from 0 to n-1 */
            for (int k = 0; k < nn; k++) {
                int piv;
                if (ipiv[k] < 0) piv = -ipiv[k] - 1;
                else piv = ipiv[k] - 1;
                if (piv != k) { float _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Forward solve L */
            for (int k = 0; k < nn; k++)
                for (int i = k + 1; i < nn; i++)
                    bv[i] -= ap[csptrs_pl(i, k, nn)] * bv[k];
            /* Diagonal solve D */
            for (int k = 0; k < nn; k++) bv[k] /= ap[csptrs_pl(k, k, nn)];
            /* Backward solve L^T */
            for (int k = nn - 1; k >= 0; k--)
                for (int i = k + 1; i < nn; i++)
                    bv[k] -= ap[csptrs_pl(i, k, nn)] * bv[i];
            /* Apply P^T: k from n-1 down to 0 */
            for (int k = nn - 1; k >= 0; k--) {
                int piv;
                if (ipiv[k] < 0) piv = -ipiv[k] - 1;
                else piv = ipiv[k] - 1;
                if (piv != k) { float _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        }
    }
}
