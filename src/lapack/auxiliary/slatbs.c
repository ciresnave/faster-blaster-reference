#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab,
                        float *x, float *scale, float *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;
}

/* slatbs: no-underscore C alias for Fortran-convention slatbs_ */
FBR_EXPORT void slatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab,
                        float *x, float *scale, float *cnorm, int *info) {
    slatbs_(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info);
}
