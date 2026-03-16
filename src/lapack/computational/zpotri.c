/* zpotri - Invert triangular Cholesky factor (double complex) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info)
{
    int nn = *n, ldav = *lda;
    *info = 0;
    if (nn <= 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = nn - 1; j >= 0; j--) {
            if (creal(a[j + j * ldav]) == 0.0 && cimag(a[j + j * ldav]) == 0.0) {
                *info = j + 1;
                return;
            }
            a[j + j * ldav] = 1.0 / a[j + j * ldav];
            double _Complex ajj = -a[j + j * ldav];
            for (int i = 0; i < j; i++)
                a[i + j * ldav] *= ajj;
            for (int k = 0; k < j; k++) {
                a[k + j * ldav] = a[k + j * ldav] / a[k + k * ldav];
                double _Complex akj = -a[k + j * ldav];
                for (int i = 0; i < k; i++)
                    a[i + j * ldav] += akj * a[i + k * ldav];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            if (creal(a[j + j * ldav]) == 0.0 && cimag(a[j + j * ldav]) == 0.0) {
                *info = j + 1;
                return;
            }
            a[j + j * ldav] = 1.0 / a[j + j * ldav];
            double _Complex ajj = -a[j + j * ldav];
            for (int i = j + 1; i < nn; i++)
                a[i + j * ldav] *= ajj;
            for (int k = j + 1; k < nn; k++) {
                a[k + j * ldav] = a[k + j * ldav] / a[k + k * ldav];
                double _Complex akj = -a[k + j * ldav];
                for (int i = k + 1; i < nn; i++)
                    a[i + j * ldav] += akj * a[i + k * ldav];
            }
        }
    }
}

FBR_EXPORT void zpotri(const char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    zpotri_(uplo, n, a, lda, info);
}
