#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c,
                        double _Complex *tol, double _Complex *d, int *in, int *info) {
    *info = 0;
    int nn = *n;

    for (int k = 0; k < nn - 1; k++) {
        if (b[k] == 0.0) {
            *info = k + 1;
            return;
        }
        d[k] = c[k] / b[k];
        b[k + 1] -= a[k] * d[k];
    }
}

/* zlagtf: no-underscore C alias for Fortran-convention zlagtf_ */
FBR_EXPORT void zlagtf(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c,
                        double _Complex *tol, double _Complex *d, int *in, int *info) {
    zlagtf_(n, a, lambda, b, c, tol, d, in, info);
}
