#include "../../../include/complex_math_builtins.h"
double clantb_(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return 0.0f;
}

/* clantb: no-underscore C alias for Fortran-convention clantb_ */
double clantb(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return clantb_(norm, uplo, n, a, lda);
}
