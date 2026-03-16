#include <blas_reference.h>
#include <math.h>

/* SPOEQUB - Compute equilibration scalings for a real symmetric PD matrix.
   s[i] = 1/sqrt(A[i,i]) */
LAPACK_KERNEL FBR_EXPORT void spoequb_(int *n, float *a, int *lda,
                                        float *s, float *scond, float *amax,
                                        int *info) {
    const int nv   = *n;
    const int ldav = *lda;
    *info = 0;
    if (nv <= 0) { *scond = 1.0F; *amax = 0.0F; return; }

    float amaxv = 0.0F;
    for (int i = 0; i < nv; i++) {
        float aii = a[(size_t)i * (size_t)ldav + (size_t)i];
        if (aii <= 0.0F) { *info = i + 1; return; }
        if (aii > amaxv) amaxv = aii;
        s[i] = 1.0F / sqrtf(aii);
    }
    *amax = amaxv;
    float smin = s[0], smax = s[0];
    for (int i = 1; i < nv; i++) {
        if (s[i] < smin) smin = s[i];
        if (s[i] > smax) smax = s[i];
    }
    *scond = (smax > 0.0F ? smin / smax : 1.0F);
}
