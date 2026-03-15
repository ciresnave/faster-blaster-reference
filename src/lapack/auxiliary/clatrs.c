#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                        float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* clatrs: no-underscore C alias for Fortran-convention clatrs_ */
FBR_EXPORT void clatrs(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                        float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    clatrs_(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info);
}
