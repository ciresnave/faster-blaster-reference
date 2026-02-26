#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void claqsp_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    *equed = 'N';
}

/* claqsp: no-underscore C alias for Fortran-convention claqsp_ */
void claqsp(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    claqsp_(uplo, n, a, lda, s, scond, amax, equed);
}
