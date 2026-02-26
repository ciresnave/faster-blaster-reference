#include "../../../include/complex_math_builtins.h"
double clantp_(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return 0.0f;
}

/* clantp: no-underscore C alias for Fortran-convention clantp_ */
double clantp(char *norm, char *uplo, int *n, float _Complex *a, int *lda) {
    return clantp_(norm, uplo, n, a, lda);
}
