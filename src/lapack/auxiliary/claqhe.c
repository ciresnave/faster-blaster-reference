#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax,
                        char *equed) {
    int nn = *n, ldav = *lda;
    float thresh = 0.1f;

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

/* claqhe: no-underscore C alias for Fortran-convention claqhe_ */
FBR_EXPORT void claqhe(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax,
                        char *equed) {
    claqhe_(uplo, n, a, lda, s, scond, amax, equed);
}
