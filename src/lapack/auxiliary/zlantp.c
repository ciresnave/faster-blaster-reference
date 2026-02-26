#include "../../../include/complex_math_builtins.h"
double zlantp_(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return 0.0;
}

/* zlantp: no-underscore C alias for Fortran-convention zlantp_ */
double zlantp(char *norm, char *uplo, int *n, double _Complex *a, int *lda) {
    return zlantp_(norm, uplo, n, a, lda);
}
