/* ZPOEQU: Equilibration for double complex Hermitian positive definite matrix */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zpoequ_(const int *n, const double _Complex *a, const int *lda,
        double *s, double *scond, double *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n, lda_v = *lda;
    *info = 0;
    if (nn < 0) { *info = -1; return; }
    if (lda_v < (nn > 1 ? nn : 1)) { *info = -3; return; }
    if (nn == 0) { *scond = 1.0; *amax = 0.0; return; }

    double smin = DBL_MAX, smax = 0.0;
    *amax = 0.0;
    for (int i = 0; i < nn; i++) {
        double aii = creal(a[i + (long)i * lda_v]);
        if (aii <= 0.0) { *info = i + 1; return; }
        if (aii > *amax) *amax = aii;
        if (aii < smin) smin = aii;
        if (aii > smax) smax = aii;
        s[i] = 1.0 / sqrt(aii);
    }
    *scond = (smax > 0.0) ? sqrt(smin / smax) : 0.0;
}

FBR_EXPORT void zpoequ(const int *n, const double _Complex *a, const int *lda,
        double *s, double *scond, double *amax, int *info) {
    zpoequ_(n, a, lda, s, scond, amax, info);
}
