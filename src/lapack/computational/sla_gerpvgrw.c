#include <blas_reference.h>
#include <math.h>

/*
 * SLA_GERPVGRW - Compute the reciprocal pivot growth factor for a general
 * real system: max|A| / max|U|.  Also exports sla_gerpvgrw__ (double
 * underscore) for Fortran compilers that mangle names with embedded '_'.
 */
static float sla_gerpvgrw_impl(int n, int ncols, float *a, int lda,
                                float *af, int ldaf) {
    float amax = 0.0F;
    for (int j = 0; j < ncols; j++) {
        for (int i = 0; i < n; i++) {
            float val = fabsf(a[(size_t)j * (size_t)lda + (size_t)i]);
            if (val > amax) amax = val;
        }
    }
    float umax = 0.0F;
    for (int j = 0; j < ncols; j++) {
        for (int i = 0; i <= j && i < n; i++) {
            float val = fabsf(af[(size_t)j * (size_t)ldaf + (size_t)i]);
            if (val > umax) umax = val;
        }
    }
    if (umax == 0.0F) return 0.0F;
    return amax / umax;
}

LAPACK_KERNEL FBR_EXPORT float sla_gerpvgrw_(int *n, int *ncols,
                                              float *a, int *lda,
                                              float *af, int *ldaf) {
    return sla_gerpvgrw_impl(*n, *ncols, a, *lda, af, *ldaf);
}

/* Fortran double-underscore variant for names with embedded '_' */
LAPACK_KERNEL FBR_EXPORT float sla_gerpvgrw__(int *n, int *ncols,
                                               float *a, int *lda,
                                               float *af, int *ldaf) {
    return sla_gerpvgrw_impl(*n, *ncols, a, *lda, af, *ldaf);
}
