#include <string.h>
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slauu2_(char *uplo, int *n, float *a, int *lda, int *info) {
    *info = 0;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        for (int i = 0; i < nn; i++) {
            float aii = a[i + i * ldav];
            float sum = aii * aii;
            for (int k = i + 1; k < nn; k++) {
                sum += a[i + k * ldav] * a[i + k * ldav];
            }
            a[i + i * ldav] = sum;
            for (int j = i + 1; j < nn; j++) {
                sum = aii * a[j + i * ldav];
                for (int k = j; k < nn; k++) {
                    sum += a[i + k * ldav] * a[j + k * ldav];
                }
                a[j + i * ldav] = sum;
            }
        }
    } else {
        for (int i = 0; i < nn; i++) {
            float aii = a[i + i * ldav];
            float sum = aii * aii;
            for (int k = 0; k < i; k++) {
                sum += a[i + k * ldav] * a[i + k * ldav];
            }
            a[i + i * ldav] = sum;
        }
    }
}

/* slauu2: no-underscore C alias for Fortran-convention slauu2_ */
FBR_EXPORT void slauu2(char *uplo, int *n, float *a, int *lda, int *info) {
    slauu2_(uplo, n, a, lda, info);
}
