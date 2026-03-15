#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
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

/* zlaqhe: no-underscore C alias for Fortran-convention zlaqhe_ */
FBR_EXPORT void zlaqhe(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                        char *equed) {
    zlaqhe_(uplo, n, a, lda, s, scond, amax, equed);
}
