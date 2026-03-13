/* CPPBEQU: Equilibration for symmetric/Hermitian positive semi-definite band matrix */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void cpbequ_(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, float *s, float *scond, float *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n, kd_v = *kd, ldab_v = *ldab;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (kd_v < 0) { *info = -3; return; }
    if (ldab_v < kd_v + 1) { *info = -5; return; }
    if (nn == 0) { *scond = (float)1; *amax = (float)0; return; }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    float smin = (float)FLT_MAX, smax = (float)0;
    *amax = (float)0;
    for (int j = 0; j < nn; j++) {
        /* In LAPACK band storage:
         * Upper: A[i,j] stored at AB[kd + i - j, j] (Fortran 1-indexed row = kd+1+i-j)
         *        Diagonal A[j,j] at AB[kd, j] (row = kd in 0-based) 
         * Lower: A[i,j] stored at AB[i - j, j] (Fortran 1-indexed row = 1+i-j)
         *        Diagonal A[j,j] at AB[0, j] (row = 0 in 0-based) */
        int row = is_upper ? kd_v : 0;
        int jj = row + (long)j * ldab_v;
        float ajj = (float)crealf(ab[jj]);
        if (ajj <= (float)0) { *info = j + 1; return; }
        if (ajj > *amax) *amax = ajj;
        if (ajj < smin) smin = ajj;
        if (ajj > smax) smax = ajj;
        s[j] = (float)1 / sqrtf(ajj);
    }
    *scond = (smax > (float)0) ? sqrtf(smin / smax) : (float)0;
}

FBR_EXPORT void cpbequ(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, float *s, float *scond, float *amax, int *info) {
    cpbequ_(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
