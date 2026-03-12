#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x,
                        double *scale, double *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* dlatrs: no-underscore C alias for Fortran-convention dlatrs_ */
FBR_EXPORT void dlatrs(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x,
                        double *scale, double *cnorm, int *info) {
    dlatrs_(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info);
}
