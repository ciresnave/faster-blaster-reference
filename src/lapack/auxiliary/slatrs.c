#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x,
                        float *scale, float *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* slatrs: no-underscore C alias for Fortran-convention slatrs_ */
FBR_EXPORT void slatrs(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x,
                        float *scale, float *cnorm, int *info) {
    slatrs_(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info);
}
