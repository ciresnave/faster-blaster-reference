#include "../../../include/complex_math_builtins.h"
double zlangb_(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return 0.0;
}

/* zlangb: no-underscore C alias for Fortran-convention zlangb_ */
double zlangb(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return zlangb_(norm, uplo, n, a, lda);
}
