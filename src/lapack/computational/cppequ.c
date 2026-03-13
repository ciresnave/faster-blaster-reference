/* CPPPEQU: Equilibration for packed symmetric/Hermitian positive definite matrix */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void cppequ_(const char *uplo, const int *n, const float _Complex *ap,
        float *s, float *scond, float *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) { *scond = (float)1; *amax = (float)0; return; }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    float smin = (float)FLT_MAX, smax = (float)0;
    *amax = (float)0;
    for (int i = 0; i < nn; i++) {
        int jj;
        if (is_upper) {
            /* Upper packed: A[i,i] at AP[i*(i+1)/2 + i] (0-based column ordering) */
            jj = i * (i + 1) / 2 + i;
        } else {
            /* Lower packed: A[i,i] at AP[i + i*(2n-i-1)/2] (0-based) */
            jj = i + i * (2 * nn - i - 1) / 2;
        }
        float aii = (float)crealf(ap[jj]);
        if (aii <= (float)0) { *info = i + 1; return; }
        if (aii > *amax) *amax = aii;
        if (aii < smin) smin = aii;
        if (aii > smax) smax = aii;
        s[i] = (float)1 / sqrtf(aii);
    }
    *scond = (smax > (float)0) ? sqrtf(smin / smax) : (float)0;
}

FBR_EXPORT void cppequ(const char *uplo, const int *n, const float _Complex *ap,
        float *s, float *scond, float *amax, int *info) {
    cppequ_(uplo, n, ap, s, scond, amax, info);
}
