#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqps_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    *equed = 'N';
}

/* claqps: no-underscore C alias for Fortran-convention claqps_ */
FBR_EXPORT void claqps(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    claqps_(uplo, n, a, lda, s, scond, amax, equed);
}
