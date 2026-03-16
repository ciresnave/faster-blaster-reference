#include <blas_reference.h>
#include <math.h>

/*
 * DPOEQUB - Compute row and column scalings to equilibrate a symmetric
 * positive definite matrix A and reduce its condition number.
 * Computes scale factors s[i] such that s[i]*A[i,j]*s[j] ~ 1.
 */
LAPACK_KERNEL FBR_EXPORT void dpoequb_(int *n, double *a, int *lda,
                                        double *s, double *scond, double *amax,
                                        int *info) {
    *info = 0;
    const int nv = *n;
    const int ldav = *lda;

    if (nv <= 0) { *scond = 1.0; *amax = 0.0; return; }

    *amax = 0.0;
    double smin = 1e308, smax = 0.0;

    /* s[i] = 1 / sqrt(A[i,i]) for positive definite A */
    for (int i = 0; i < nv; i++) {
        double aii = a[(size_t)i * (size_t)ldav + (size_t)i];
        if (aii > *amax) { *amax = aii; }
        if (aii <= 0.0) { *info = i + 1; return; }
        s[i] = 1.0 / sqrt(aii);
        if (s[i] > smax) { smax = s[i]; }
        if (s[i] < smin) { smin = s[i]; }
    }
    *scond = (smax > 0.0) ? smin / smax : 1.0;
}
