#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab,
                        int *ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    *info = 0;
    *scale = 1.0f;
    int nn = *n;

    if (nn == 0)
        return;
}
