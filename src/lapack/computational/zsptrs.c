/**
 * @file zsptrs.c
 * @brief Reference implementation of ZSPTRS (Complex double symmetric packed system solve)
 */
#include <blas_reference.h>

static inline int zsptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zsptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap,
                            int *ipiv, double _Complex *b, int *ldb, int *info)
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
        double _Complex *bv = b + (ptrdiff_t)rhs * ldb_val;
        if (is_upper) {
            for (int k = nn - 1; k >= 0; k--) {
                int piv = (ipiv[k] < 0) ? (-ipiv[k] - 1) : (ipiv[k] - 1);
                if (piv != k) { double _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            for (int j = 0; j < nn; j++)
                for (int i = j + 1; i < nn; i++)
                    bv[i] -= ap[zsptrs_pu(j, i)] * bv[j];
            for (int j = 0; j < nn; j++) bv[j] /= ap[zsptrs_pu(j, j)];
            for (int j = nn - 1; j >= 0; j--)
                for (int i = 0; i < j; i++)
                    bv[i] -= ap[zsptrs_pu(i, j)] * bv[j];
            for (int k = 0; k < nn; k++) {
                int piv = (ipiv[k] < 0) ? (-ipiv[k] - 1) : (ipiv[k] - 1);
                if (piv != k) { double _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        } else {
            for (int k = 0; k < nn; k++) {
                int piv = (ipiv[k] < 0) ? (-ipiv[k] - 1) : (ipiv[k] - 1);
                if (piv != k) { double _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            for (int k = 0; k < nn; k++)
                for (int i = k + 1; i < nn; i++)
                    bv[i] -= ap[zsptrs_pl(i, k, nn)] * bv[k];
            for (int k = 0; k < nn; k++) bv[k] /= ap[zsptrs_pl(k, k, nn)];
            for (int k = nn - 1; k >= 0; k--)
                for (int i = k + 1; i < nn; i++)
                    bv[k] -= ap[zsptrs_pl(i, k, nn)] * bv[i];
            for (int k = nn - 1; k >= 0; k--) {
                int piv = (ipiv[k] < 0) ? (-ipiv[k] - 1) : (ipiv[k] - 1);
                if (piv != k) { double _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zsptrs(char *uplo, int *n, int *nrhs, double _Complex *ap,
                           int *ipiv, double _Complex *b, int *ldb, int *info) {
    zsptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
}

