#include <blas_reference.h>
#include <math.h>

/*
 * ZSYEQUB - Compute row and column scalings to equilibrate a complex
 * symmetric matrix A.  s[i] = 1 / sqrt( |A[i,i]| )
 */
LAPACK_KERNEL FBR_EXPORT void zsyequb_(char *uplo, int *n, double _Complex *a,
                                        int *lda, double *s, double *scond,
                                        double *amax, double _Complex *work,
                                        int *info) {
    const int nv   = *n;
    const int ldav = *lda;
    *info = 0;

    if (nv <= 0) {
        *scond = 1.0;
        *amax  = 0.0;
        return;
    }

    double smaxv = 0.0;
    for (int i = 0; i < nv; i++) {
        double aii = cabs(a[(size_t)i * (size_t)ldav + (size_t)i]);
        if (aii <= 0.0) {
            *info = i + 1;
            return;
        }
        if (aii > smaxv) smaxv = aii;
        s[i] = 1.0 / sqrt(aii);
    }
    *amax = smaxv;

    double sminv = s[0], smaxs = s[0];
    for (int i = 1; i < nv; i++) {
        if (s[i] < sminv) sminv = s[i];
        if (s[i] > smaxs) smaxs = s[i];
    }
    *scond = (smaxs > 0.0 ? sminv / smaxs : 1.0);
    (void)uplo; (void)work;
}
