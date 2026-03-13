/* CPOEQU: Equilibration for complex Hermitian positive definite matrix */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void cpoequ_(const int *n, const float _Complex *a, const int *lda,
        float *s, float *scond, float *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n, lda_v = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (lda_v < (nn > 1 ? nn : 1)) { *info = -3; return; }
    if (nn == 0) { *scond = 1.0f; *amax = 0.0f; return; }

    float smin = FLT_MAX, smax = 0.0f;
    *amax = 0.0f;
    for (int i = 0; i < nn; i++) {
        /* Diagonal of Hermitian matrix is real */
        float aii = crealf(a[i + (long)i * lda_v]);
        if (aii <= 0.0f) { *info = i + 1; return; }
        if (aii > *amax) *amax = aii;
        if (aii < smin) smin = aii;
        if (aii > smax) smax = aii;
        s[i] = 1.0f / sqrtf(aii);
    }
    *scond = (smax > 0.0f) ? sqrtf(smin / smax) : 0.0f;
}

FBR_EXPORT void cpoequ(const int *n, const float _Complex *a, const int *lda,
        float *s, float *scond, float *amax, int *info) {
    cpoequ_(n, a, lda, s, scond, amax, info);
}
