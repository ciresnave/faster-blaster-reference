#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                        double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0;
    int nn = *n, ldav = *lda;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        x[i] = x[i] / *scale;
    }
}

/* zlatrs: no-underscore C alias for Fortran-convention zlatrs_ */
FBR_EXPORT void zlatrs(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                        double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    zlatrs_(uplo, trans, diag, normin, n, a, lda, x, scale, cnorm, info);
}
