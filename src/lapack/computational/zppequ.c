/* ZPPPEQU: Equilibration for packed symmetric/Hermitian positive definite matrix */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zppequ_(const char *uplo, const int *n, const double _Complex *ap,
        double *s, double *scond, double *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) { *scond = (double)1; *amax = (double)0; return; }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    double smin = (double)DBL_MAX, smax = (double)0;
    *amax = (double)0;
    for (int i = 0; i < nn; i++) {
        int jj;
        if (is_upper) {
            /* Upper packed: A[i,i] at AP[i*(i+1)/2 + i] (0-based column ordering) */
            jj = i * (i + 1) / 2 + i;
        } else {
            /* Lower packed: A[i,i] at AP[i + i*(2n-i-1)/2] (0-based) */
            jj = i + i * (2 * nn - i - 1) / 2;
        }
        double aii = (double)creal(ap[jj]);
        if (aii <= (double)0) { *info = i + 1; return; }
        if (aii > *amax) *amax = aii;
        if (aii < smin) smin = aii;
        if (aii > smax) smax = aii;
        s[i] = (double)1 / sqrt(aii);
    }
    *scond = (smax > (double)0) ? sqrt(smin / smax) : (double)0;
}

FBR_EXPORT void zppequ(const char *uplo, const int *n, const double _Complex *ap,
        double *s, double *scond, double *amax, int *info) {
    zppequ_(uplo, n, ap, s, scond, amax, info);
}
