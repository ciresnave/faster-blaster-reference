#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol,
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

/* slagts: no-underscore C alias for Fortran-convention slagts_ */
FBR_EXPORT void slagts(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol,
                        int *info) {
    slagts_(job, n, a, b, c, d, in, y, tol, info);
}
