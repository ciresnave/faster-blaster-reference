#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqp2_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    *equed = 'N';
}

/* claqp2: no-underscore C alias for Fortran-convention claqp2_ */
FBR_EXPORT void claqp2(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    claqp2_(uplo, n, a, lda, s, scond, amax, equed);
}
