#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX void zlaqsb_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    *equed = 'N';
}

/* zlaqsb: no-underscore C alias for Fortran-convention zlaqsb_ */
void zlaqsb(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond,
                        double _Complex *amax, char *equed) {
    zlaqsb_(uplo, n, a, lda, s, scond, amax, equed);
}
