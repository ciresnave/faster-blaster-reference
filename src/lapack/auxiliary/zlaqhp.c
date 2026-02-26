#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void zlaqhp_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    *equed = 'N';
}

/* zlaqhp: no-underscore C alias for Fortran-convention zlaqhp_ */
void zlaqhp(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqhp_(uplo, n, a, lda, s, scond, amax, equed);
}
