#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                        char *equed) {
    int nn = *n, ldav = *lda;
    double thresh = 0.1;

    *equed = 'N';
    if (*scond >= thresh)
        return;

    *equed = 'Y';
    if (*uplo == 'U' || *uplo == 'u') {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                a[i + j * ldav] *= s[i] * s[j];
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = j; i < nn; i++) {
                a[i + j * ldav] *= s[i] * s[j];
            }
        }
    }
}
