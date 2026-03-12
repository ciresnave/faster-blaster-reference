#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale,
                        float *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* slatps: no-underscore C alias for Fortran-convention slatps_ */
FBR_EXPORT void slatps(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale,
                        float *cnorm, int *info) {
    slatps_(uplo, trans, diag, normin, n, ap, x, scale, cnorm, info);
}
