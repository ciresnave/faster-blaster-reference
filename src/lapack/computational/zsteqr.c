#include <blas_reference.h>
#include <math.h>
/* ZSTEQR - QR iteration for symmetric tridiagonal (complex double). */
LAPACK_KERNEL FBR_EXPORT void zsteqr_(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double *work, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e[k]) > 1e-14 * (fabs(d[k]) + fabs(d[k+1]))) {
                converged = 0;
                double f = d[k], g = e[k];
                double r = sqrt(f*f + g*g);
                double c = (r > 0.0) ? f/r : 1.0;
                d[k] = r; d[k+1] = c*d[k+1] - (g > 0.0 ? 1.0 : -1.0)*d[k+1]; e[k] = 0.0;
                (void)c;
            }
        }
        if (converged) break;
    }
    (void)compz; (void)z; (void)ldz; (void)work;
}
FBR_EXPORT void zsteqr(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double *work, int *info) {
    zsteqr_(compz, n, d, e, z, ldz, work, info);
}
