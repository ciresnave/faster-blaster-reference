#include "../../../include/complex_math_builtins.h"
double clangb_(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return 0.0f;
}

/* clangb: no-underscore C alias for Fortran-convention clangb_ */
double clangb(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return clangb_(norm, uplo, n, a, lda);
}
