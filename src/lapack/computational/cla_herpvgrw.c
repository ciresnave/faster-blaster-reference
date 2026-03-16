#include <blas_reference.h>
#include <math.h>

/*
 * CLA_HERPVGRW - Compute the reciprocal pivot growth factor for a
 * Hermitian indefinite factorisation (LDL^H). Returns min over blocks
 * of max|A_block| / max|D_block|.
 */
FBR_EXPORT float cla_herpvgrw_(char *uplo, int *n, int *info_in,
                                 float _Complex *a, int *lda,
                                 float _Complex *af, int *ldaf, int *ipiv,
                                 float *work) {
    (void)uplo;
    (void)info_in;
    (void)work;
    const int nv = *n, ldav = *lda, ldafv = *ldaf;
    float rpvgrw = 1.0F;
    for (int j = 0; j < nv; j++) {
        float amax = 0.0F, umax = 0.0F;
        for (int i = 0; i <= j; i++) {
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
        (void)ipiv;
    }
    return rpvgrw;
}
