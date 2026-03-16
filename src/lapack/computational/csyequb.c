#include <blas_reference.h>
#include <math.h>

/*
 * CSYEQUB - Compute row and column scalings intended to equilibrate a
 * complex symmetric matrix A and reduce its condition number.
 * s[i] = 1 / sqrt( |A[i,i]| )
 */
LAPACK_KERNEL FBR_EXPORT void csyequb_(char *uplo, int *n, float _Complex *a, int *lda,
                                        float *s, float *scond, float *amax,
                                        int *info) {
    const int nv   = *n;
    const int ldav = *lda;
    *info = 0;

    if (nv <= 0) {
        *scond = 1.0F;
        *amax  = 0.0F;
        return;
    }

    float smaxv = 0.0F;
    for (int i = 0; i < nv; i++) {
        float aii = cabsf(a[(size_t)i * (size_t)ldav + (size_t)i]);
        if (aii <= 0.0F) {
            *info = i + 1;
            return;
        }
        if (aii > smaxv) smaxv = aii;
        s[i] = 1.0F / sqrtf(aii);
    }
    *amax = smaxv;

    float sminv = s[0], smaxs = s[0];
    for (int i = 1; i < nv; i++) {
        if (s[i] < sminv) sminv = s[i];
        if (s[i] > smaxs) smaxs = s[i];
    }
    *scond = (smaxs > 0.0F ? sminv / smaxs : 1.0F);
    (void)uplo;
}
