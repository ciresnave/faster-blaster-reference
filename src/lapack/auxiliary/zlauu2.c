#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void zlauu2_(char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    *info = 0;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        for (int i = 0; i < nn; i++) {
            double _Complex aii = a[i + i * ldav];
            double _Complex sum = aii * aii;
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
            double _Complex aii = a[i + i * ldav];
            double _Complex sum = aii * aii;
            for (int k = 0; k < i; k++) {
                sum += a[i + k * ldav] * a[i + k * ldav];
            }
            a[i + i * ldav] = sum;
        }
    }
}

/* zlauu2: no-underscore C alias for Fortran-convention zlauu2_ */
FBR_EXPORT void zlauu2(char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    zlauu2_(uplo, n, a, lda, info);
}
