/**
 * @file zsptrs.c
 * @brief Reference implementation of ZSPTRS (Complex double symmetric packed system solve)
 */
#include <blas_reference.h>

static inline int zsptrs_pu(int i, int j) {
    return ((j * (j + 1)) / 2) + i;
}
static inline int zsptrs_pl(int i, int j, int n) {
    return ((j * (((2 * n) - j) + 1)) / 2) + (i - j);
}

LAPACK_KERNEL FBR_EXPORT void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap,
                            int *ipiv, double _Complex *b, int *ldb, int *info)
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
        const double _Complex diagonal = is_upper ? ap[zsptrs_pu(j, j)] : ap[zsptrs_pl(j, j, nn)];

        if (diagonal == 0.0) {
            *info = j + 1;
            return;
        }
    }

    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        double _Complex *bv = b + (ptrdiff_t)rhs * ldb_val;
        if (is_upper) {
            for (int k = nn - 1; k >= 0; k--) {
                int piv = (ipiv[k] < 0) ? (-ipiv[k] - 1) : (ipiv[k] - 1);
                if (piv != k) { double _Complex t = bv[k]; bv[k] = bv[piv]; bv[piv] = t; }
            }
            /* Backward sub with U (solve U*y = b) */
            for (int j = nn - 1; j >= 0; j--)
                for (int i = 0; i < j; i++)
                    bv[i] -= ap[zsptrs_pu(i, j)] * bv[j];
            /* Diagonal solve D */
            for (int j = 0; j < nn; j++)
                bv[j] /= ap[zsptrs_pu(j, j)];
            /* Forward sub with U^T (solve U^T*x = z) */
            for (int j = 0; j < nn; j++)
                for (int i = j + 1; i < nn; i++)
                    bv[i] -= ap[zsptrs_pu(j, i)] * bv[j];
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
