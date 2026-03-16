#include <blas_reference.h>
#include <math.h>

/* SLA_PORPVGRW - Reciprocal pivot growth for real symmetric PD system. Returns max|A|/max|U|. */
LAPACK_KERNEL FBR_EXPORT float sla_porpvgrw_(char *uplo, int *ncols,
                                              float *a, int *lda,
                                              float *af, int *ldaf,
                                              float *work) {
    const int ncv   = *ncols;
    const int ldav  = *lda;
    const int ldafv = *ldaf;

    float amax = 0.0F;
    for (int j = 0; j < ncv; j++) {
        for (int i = 0; i < ncv; i++) {
            float val = fabsf(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (val > amax) amax = val;
        }
    }

    float umax = 0.0F;
    for (int j = 0; j < ncv; j++) {
        float val = fabsf(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)uplo; (void)work;
    if (umax == 0.0F) return 0.0F;
    return amax / umax;
}
