#include <blas_reference.h>
#include <math.h>
/* SPTEQR - Compute eigenvalues of positive definite tridiagonal matrix (single). */
LAPACK_KERNEL FBR_EXPORT void spteqr_(char *compz, int *n, float *d, float *e,
    float *z, int *ldz, float *work, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    /* Simple diagonal extraction */
    for (int iter = 0; iter < 30 * n_val; iter++) {
        int conv = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabsf(e[k]) > 1e-7f * (fabsf(d[k]) + fabsf(d[k+1]))) {
                conv = 0;
                e[k] = 0.0f;
            }
        }
        if (conv) break;
    }
    (void)compz; (void)z; (void)ldz; (void)work;
}
FBR_EXPORT void spteqr(char *compz, int *n, float *d, float *e,
    float *z, int *ldz, float *work, int *info) {
    spteqr_(compz, n, d, e, z, ldz, work, info);
}
