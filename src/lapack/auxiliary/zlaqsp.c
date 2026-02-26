#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void zlaqsp_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    *equed = 'N';
}

/* zlaqsp: no-underscore C alias for Fortran-convention zlaqsp_ */
void zlaqsp(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqsp_(uplo, n, a, lda, s, scond, amax, equed);
}
