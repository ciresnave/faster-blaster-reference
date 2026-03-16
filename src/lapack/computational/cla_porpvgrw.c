#include <blas_reference.h>
#include <math.h>

/*
 * CLA_PORPVGRW - Compute the reciprocal pivot growth factor for a complex
 * Hermitian positive-definite system.  Returns max|A| / max|U|.
 */
LAPACK_KERNEL FBR_EXPORT float cla_porpvgrw_(char *uplo, int *ncols,
                                              float _Complex *a, int *lda,
                                              float _Complex *af, int *ldaf,
                                              float *work) {
    const int ncv = *ncols;
    const int ldav = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    /* max absolute value in A */
    float amax = 0.0F;
    for (int j = 0; j < ncv; j++) {
        int istart = upper ? j : 0;
        int iend   = upper ? j : j;
        for (int i = istart; i <= iend; i++) {
            float val = cabsf(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
        /* Also lower/upper symmetric half */
        istart = upper ? 0 : j;
        iend   = upper ? j : ncv - 1;
        for (int i = istart; i <= iend; i++) {
            float val = cabsf(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
    }

    /* max absolute diagonal of Cholesky factor U (upper) */
    float umax = 0.0F;
    for (int j = 0; j < ncv; j++) {
        float val = cabsf(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)work;
    if (umax == 0.0F) return 0.0F;
    return amax / umax;
}
