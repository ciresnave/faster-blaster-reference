#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                        int *info) {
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

/* dlagts: no-underscore C alias for Fortran-convention dlagts_ */
FBR_EXPORT void dlagts(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                        int *info) {
    dlagts_(job, n, a, b, c, d, in, y, tol, info);
}
