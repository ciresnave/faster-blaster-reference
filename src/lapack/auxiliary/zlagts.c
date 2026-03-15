#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c,
                        double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info) {
    *info = 0;
    int nn = *n;

    if (*job > 0) {
        y[0] = y[0] / b[0];
        for (int k = 1; k < nn; k++) {
            y[k] = (y[k] - a[k - 1] * y[k - 1]) / b[k];
        }
    } else {
        y[nn - 1] = y[nn - 1] / b[nn - 1];
        for (int k = nn - 2; k >= 0; k--) {
            y[k] = (y[k] - c[k] * y[k + 1]) / b[k];
        }
    }
}

/* zlagts: no-underscore C alias for Fortran-convention zlagts_ */
FBR_EXPORT void zlagts(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c,
                        double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info) {
    zlagts_(job, n, a, b, c, d, in, y, tol, info);
}
