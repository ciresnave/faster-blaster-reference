#include <blas_reference.h>
#include <math.h>

/*
 * CPOEQUB - Compute row and column scalings for a complex Hermitian
 * positive-definite matrix for equilibration.
 * s[i] = 1 / sqrt( Re( A[i,i] ) )
 */
LAPACK_KERNEL FBR_EXPORT void cpoequb_(int *n, float _Complex *a, int *lda,
                                        float *s, float *scond, float *amax,
                                        int *info) {
    const int nv = *n;
    const int ldav = *lda;
    *info = 0;

    if (nv <= 0) {
        *scond = 1.0F;
        *amax = 0.0F;
        return;
    }

    /* Compute s[i] = 1 / sqrt( Re( A[i,i] ) ) */
    float smin = 0.0F, smaxv = 0.0F;
    for (int i = 0; i < nv; i++) {
        float aii = crealf(a[(size_t)i * (size_t)ldav + (size_t)i]);
        if (aii <= 0.0F) {
            *info = i + 1;
            return;
        }
        if (aii > smaxv) smaxv = aii;
        if (s[i] == 0.0F || smin == 0.0F) {
            /* initialise */
        }
        s[i] = 1.0F / sqrtf(aii);
    }

    /* Recompute amax, smin, smaxv using s[] */
    *amax = smaxv;
    float sminv = s[0], smaxs = s[0];
    for (int i = 1; i < nv; i++) {
        if (s[i] < sminv) sminv = s[i];
        if (s[i] > smaxs) smaxs = s[i];
    }
    *scond = (smaxs > 0.0F ? sminv / smaxs : 1.0F);
}
