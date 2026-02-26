#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void zlaqsy_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    *equed = 'N';
}

/* zlaqsy: no-underscore C alias for Fortran-convention zlaqsy_ */
void zlaqsy(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqsy_(uplo, n, a, lda, s, scond, amax, equed);
}
