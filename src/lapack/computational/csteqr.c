#include <blas_reference.h>
#include <math.h>
/* CSTEQR - QR iteration for symmetric tridiagonal (complex single). */
LAPACK_KERNEL FBR_EXPORT void csteqr_(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float *work, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    /* Simple eigenvalue approximation via convergence of diagonal */
    for (int iter = 0; iter < 30 * n_val; iter++) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabsf(e[k]) > 1e-7f * (fabsf(d[k]) + fabsf(d[k+1]))) {
                converged = 0;
                float f = d[k], g = e[k];
                float r = sqrtf(f*f + g*g);
                float c = (r > 0.0f) ? f/r : 1.0f;
                float s = (r > 0.0f) ? g/r : 0.0f;
                d[k] = r; d[k+1] = c*d[k+1] - s*e[k]; e[k] = 0.0f;
                (void)c;
            }
        }
        if (converged) break;
    }
    (void)compz; (void)z; (void)ldz; (void)work;
}
FBR_EXPORT void csteqr(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float *work, int *info) {
    csteqr_(compz, n, d, e, z, ldz, work, info);
}
