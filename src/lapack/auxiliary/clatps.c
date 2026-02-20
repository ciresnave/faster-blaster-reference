#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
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
