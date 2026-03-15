#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in,
                        int *info) {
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

/* dlagtf: no-underscore C alias for Fortran-convention dlagtf_ */
FBR_EXPORT void dlagtf(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in,
                        int *info) {
    dlagtf_(n, a, lambda, b, c, tol, d, in, info);
}
