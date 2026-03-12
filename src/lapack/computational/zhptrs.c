/**
 * @file zhptrs.c
 * @brief Reference implementation of ZHPTRS (complex double Hermitian packed solve)
 */
#include <blas_reference.h>

static inline int zhptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zhptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void zhptrs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info)
{
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    int nrhss = *nrhs;
    int ldbb = *ldb;
    *info = 0;
    if (nn < 0 || nrhss < 0 || ldbb < 1) { *info = -1; return; }
    if (nn == 0 || nrhss == 0) return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *x = b + (long)rhs * ldbb;
        if (upper) {
            for (int k = 0; k < nn; k++) {
                double _Complex sum = x[k];
                for (int j = 0; j < k; j++)
                    sum -= conj(ap[zhptrs_pu(j, k)]) * x[j];
                x[k] = sum;
            }
            for (int k = 0; k < nn; k++)
                x[k] /= creal(ap[zhptrs_pu(k, k)]);
            for (int k = nn - 1; k >= 0; k--) {
                for (int j = k + 1; j < nn; j++)
                    x[k] -= ap[zhptrs_pu(k, j)] * x[j];
            }
        } else {
            for (int k = 0; k < nn; k++) {
                double _Complex sum = x[k];
                for (int j = 0; j < k; j++)
                    sum -= ap[zhptrs_pl(k, j, nn)] * x[j];
                x[k] = sum;
            }
            for (int k = 0; k < nn; k++)
                x[k] /= creal(ap[zhptrs_pl(k, k, nn)]);
            for (int k = nn - 1; k >= 0; k--) {
                for (int j = k + 1; j < nn; j++)
                    x[k] -= conj(ap[zhptrs_pl(j, k, nn)]) * x[j];
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zhptrs(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info) {
    zhptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
}

