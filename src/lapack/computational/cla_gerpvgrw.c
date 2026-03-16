#include <blas_reference.h>
#include <math.h>

/*
 * CLA_GERPVGRW - Compute the reciprocal pivot growth factor
 *   max_i( max_j |A_ij| / max_j |U_ij| )
 * for a general matrix A with LU factorisation stored in AF.
 * Returns the reciprocal pivot growth (smaller = better conditioned).
 */
FBR_EXPORT float cla_gerpvgrw_(int *n, int *ncols,
                                 float _Complex *a, int *lda,
                                 float _Complex *af, int *ldaf) {
    const int nv = *ncols, nav = *n, ldav = *lda, ldafv = *ldaf;
    float rpvgrw = 1.0F;
    for (int j = 0; j < nv; j++) {
        float amax = 0.0F, umax = 0.0F;
        for (int i = 0; i < nav; i++) {
            float v = cabsf(a[i + (ptrdiff_t)j * ldav]);
            if (v > amax) { amax = v; }
        }
        for (int i = 0; i <= j; i++) {
            float v = cabsf(af[i + (ptrdiff_t)j * ldafv]);
            if (v > umax) { umax = v; }
        }
        if (umax != 0.0F) {
            float ratio = amax / umax;
            if (ratio < rpvgrw) { rpvgrw = ratio; }
        }
    }
    return rpvgrw;
}
