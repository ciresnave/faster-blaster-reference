#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    *equed = 'N';
}

/* claqsy: no-underscore C alias for Fortran-convention claqsy_ */
void claqsy(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond,
                        float _Complex *amax, char *equed) {
    claqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
