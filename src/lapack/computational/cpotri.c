/* cpotri - Invert triangular Cholesky factor (float complex) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info)
{
    int nn = *n, ldav = *lda;
    *info = 0;
    if (nn <= 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = nn - 1; j >= 0; j--) {
            if (crealf(a[j + j * ldav]) == 0.0f && cimagf(a[j + j * ldav]) == 0.0f) {
                *info = j + 1;
                return;
            }
            a[j + j * ldav] = 1.0f / a[j + j * ldav];
            float _Complex ajj = -a[j + j * ldav];
            for (int i = 0; i < j; i++)
                a[i + j * ldav] *= ajj;
            for (int k = 0; k < j; k++) {
                a[k + j * ldav] = a[k + j * ldav] / a[k + k * ldav];
                float _Complex akj = -a[k + j * ldav];
                for (int i = 0; i < k; i++)
                    a[i + j * ldav] += akj * a[i + k * ldav];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            if (crealf(a[j + j * ldav]) == 0.0f && cimagf(a[j + j * ldav]) == 0.0f) {
                *info = j + 1;
                return;
            }
            a[j + j * ldav] = 1.0f / a[j + j * ldav];
            float _Complex ajj = -a[j + j * ldav];
            for (int i = j + 1; i < nn; i++)
                a[i + j * ldav] *= ajj;
            for (int k = j + 1; k < nn; k++) {
                a[k + j * ldav] = a[k + j * ldav] / a[k + k * ldav];
                float _Complex akj = -a[k + j * ldav];
                for (int i = k + 1; i < nn; i++)
                    a[i + j * ldav] += akj * a[i + k * ldav];
            }
        }
    }
}

FBR_EXPORT void cpotri(const char *uplo, int *n, float _Complex *a, int *lda, int *info) {
    cpotri_(uplo, n, a, lda, info);
}
