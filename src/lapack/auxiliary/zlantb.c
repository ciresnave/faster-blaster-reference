#include "../../../include/complex_math_builtins.h"
double zlantb_(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return 0.0;
}

/* zlantb: no-underscore C alias for Fortran-convention zlantb_ */
double zlantb(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return zlantb_(norm, uplo, n, a, lda);
}
