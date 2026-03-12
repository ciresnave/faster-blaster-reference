#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
                        float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* clatps: no-underscore C alias for Fortran-convention clatps_ */
FBR_EXPORT void clatps(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
                        float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    clatps_(uplo, trans, diag, normin, n, ap, x, scale, cnorm, info);
}
