#include <blas_reference.h>
#include <math.h>

/* SLA_SYRPVGRW - Reciprocal pivot growth for float symmetric LDL^T. */
LAPACK_KERNEL FBR_EXPORT float sla_syrpvgrw_(char *uplo, int *n, int *info_in,
                                              float *a, int *lda, float *af,
                                              int *ldaf, int *ipiv, float *work) {
    const int nv    = *n;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    (void)info_in; (void)ipiv; (void)work;

    float amax = 0.0F;
    if (upper) {
        for (int j = 0; j < nv; j++)
            for (int i = 0; i <= j; i++) {
                float v = fabsf(a[(size_t)j * (size_t)ldav + (size_t)i]);
                if (v > amax) amax = v;
            }
    } else {
        for (int j = 0; j < nv; j++)
            for (int i = j; i < nv; i++) {
                float v = fabsf(a[(size_t)j * (size_t)ldav + (size_t)i]);
                if (v > amax) amax = v;
            }
    }

    float umax = 0.0F;
    for (int j = 0; j < nv; j++) {
        float v = fabsf(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (v > umax) umax = v;
    }

    if (umax == 0.0F) return 1.0F;
    return amax / umax;
}
