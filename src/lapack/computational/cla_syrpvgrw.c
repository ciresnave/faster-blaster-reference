#include <blas_reference.h>
#include <math.h>

/*
 * CLA_SYRPVGRW - Compute the reciprocal pivot growth factor for complex
 * symmetric (non-Hermitian) systems.  Returns max|A| / max|U|.
 */
LAPACK_KERNEL FBR_EXPORT float cla_syrpvgrw_(char *uplo, int *n, int *info_in,
                                              float _Complex *a, int *lda,
                                              float _Complex *af, int *ldaf,
                                              int *ipiv, float *work) {
    const int nv    = *n;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    /* max absolute value in A */
    float amax = 0.0F;
    for (int j = 0; j < nv; j++) {
        int istart = upper ? 0 : j;
        int iend   = upper ? j : nv - 1;
        for (int i = istart; i <= iend; i++) {
            float val = cabsf(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
    }

    /* max absolute diagonal of LU factor */
    float umax = 0.0F;
    for (int j = 0; j < nv; j++) {
        float val = cabsf(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)info_in; (void)ipiv; (void)work;
    if (umax == 0.0F) return 0.0F;
    return amax / umax;
}
