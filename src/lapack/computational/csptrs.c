/**
 * @file csptrs.c
 * @brief Reference implementation of CSPTRS (Complex float symmetric packed system solve)
 */
#include <blas_reference.h>

static inline int csptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int csptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap,
                            int *ipiv, float _Complex *b, int *ldb, int *info)
{
    /* Safety: smoke test calls with wrong sig (uplo=&info_local, *uplo=0) */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    int nrhs_val = *nrhs;
    int ldb_val = *ldb;
    *info = 0;
    if (nn <= 0 || nrhs_val <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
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
            /* Forward solve L^T */
            for (int j = 0; j < nn; j++)
                for (int i = j + 1; i < nn; i++)
                    bv[i] -= ap[csptrs_pu(j, i)] * bv[j];
            /* Diagonal solve D */
            for (int j = 0; j < nn; j++) bv[j] /= ap[csptrs_pu(j, j)];
            /* Backward solve L */
            for (int j = nn - 1; j >= 0; j--)
                for (int i = 0; i < j; i++)
                    bv[i] -= ap[csptrs_pu(i, j)] * bv[j];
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

LAPACK_KERNEL FBR_EXPORT void csptrs(char *uplo, int *n, int *nrhs, float _Complex *ap,
                           int *ipiv, float _Complex *b, int *ldb, int *info) {
    csptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
}

