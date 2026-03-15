#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale,
                        double *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* dlatps: no-underscore C alias for Fortran-convention dlatps_ */
FBR_EXPORT void dlatps(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale,
                        double *cnorm, int *info) {
    dlatps_(uplo, trans, diag, normin, n, ap, x, scale, cnorm, info);
}
