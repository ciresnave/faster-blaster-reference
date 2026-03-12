#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info) {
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

/* slagtf: no-underscore C alias for Fortran-convention slagtf_ */
FBR_EXPORT void slagtf(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info) {
    slagtf_(n, a, lambda, b, c, tol, d, in, info);
}
