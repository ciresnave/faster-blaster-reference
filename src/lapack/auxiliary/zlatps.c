#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap,
                        double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* zlatps: no-underscore C alias for Fortran-convention zlatps_ */
FBR_EXPORT void zlatps(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap,
                        double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    zlatps_(uplo, trans, diag, normin, n, ap, x, scale, cnorm, info);
}
