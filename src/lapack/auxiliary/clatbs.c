#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab,
                        int *ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;
}

/* clatbs: no-underscore C alias for Fortran-convention clatbs_ */
FBR_EXPORT void clatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab,
                        int *ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    clatbs_(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info);
}
