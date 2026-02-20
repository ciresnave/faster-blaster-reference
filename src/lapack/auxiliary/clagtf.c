#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c,
                        float _Complex *tol, float _Complex *d, int *in, int *info) {
    *info = 0;
    int nn = *n;

    for (int k = 0; k < nn - 1; k++) {
        if (b[k] == 0.0f) {
            *info = k + 1;
            return;
        }
        d[k] = c[k] / b[k];
        b[k + 1] -= a[k] * d[k];
    }
}
