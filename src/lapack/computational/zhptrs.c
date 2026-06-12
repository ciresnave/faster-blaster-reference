/**
 * @file zhptrs.c
 * @brief Reference implementation of ZHPTRS (complex double Hermitian packed solve)
 */
#include <blas_reference.h>

static inline int zhptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zhptrs_pl(int i, int j, int n) {
    return j * (2 * n - j + 1) / 2 + (i - j);
}

LAPACK_KERNEL FBR_EXPORT void zhptrs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info)
{
    int nn;
    int nrhss;
    int ldbb;
    int upper;

    (void)ipiv;

    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    nn = *n;
    nrhss = *nrhs;
    ldbb = *ldb;
    *info = 0;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhss < 0) {
        *info = -3;
        return;
    }
    if (ldbb < ((nn > 0) ? nn : 1)) {
        *info = -7;
        return;
    }
    if (nn == 0 || nrhss == 0) {
        return;
    }

    upper = (*uplo == 'U' || *uplo == 'u');
    for (int rhs = 0; rhs < nrhss; rhs++) {
        double _Complex *x = b + (long)rhs * ldbb;
        if (upper) {
            for (int k = nn - 1; k >= 0; k--) {
                double _Complex sum = x[k];

                for (int j = k + 1; j < nn; j++) {
                    sum -= ap[zhptrs_pu(k, j)] * x[j];
                }
                x[k] = sum;
            }
            for (int k = 0; k < nn; k++) {
                x[k] /= creal(ap[zhptrs_pu(k, k)]);
            }
            for (int k = 0; k < nn; k++) {
                double _Complex sum = x[k];

                for (int j = 0; j < k; j++) {
                    sum -= conj(ap[zhptrs_pu(j, k)]) * x[j];
                }
                x[k] = sum;
            }
        } else {
            for (int k = 0; k < nn; k++) {
                double _Complex sum = x[k];
                for (int j = 0; j < k; j++) {
                    sum -= ap[zhptrs_pl(k, j, nn)] * x[j];
                }
                x[k] = sum;
            }
            for (int k = 0; k < nn; k++) {
                x[k] /= creal(ap[zhptrs_pl(k, k, nn)]);
            }
            for (int k = nn - 1; k >= 0; k--) {
                for (int j = k + 1; j < nn; j++) {
                    x[k] -= conj(ap[zhptrs_pl(j, k, nn)]) * x[j];
                }
            }
        }
    }
}
