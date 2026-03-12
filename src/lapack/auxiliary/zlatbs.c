#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab,
                        int *ldab, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n;

    if (nn == 0)
        return;
}

/* zlatbs: no-underscore C alias for Fortran-convention zlatbs_ */
FBR_EXPORT void zlatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab,
                        int *ldab, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    zlatbs_(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info);
}
