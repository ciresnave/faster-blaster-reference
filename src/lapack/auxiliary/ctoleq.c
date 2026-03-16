/* ctoleq - Tolerance equilibration check
 * Sets *info_val = 0 if scale factors r[],c[] are within tolerance of 1.0,
 * otherwise *info_val = 1 indicating equilibration was applied. */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void ctoleq_(int *n, float *r, float *c, float *tol, float *info_val) {
    int nn = *n;
    float t = *tol;
    *info_val = 0.0f;
    if (nn <= 0 || t <= 0.0f) return;
    for (int i = 0; i < nn; i++) {
        if (r[i] < t || r[i] > 1.0f / t) { *info_val = 1.0f; return; }
        if (c[i] < t || c[i] > 1.0f / t) { *info_val = 1.0f; return; }
    }
}

