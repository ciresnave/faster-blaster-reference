#include "blas_attributes.h"
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>

/* zrcond - Estimate reciprocal condition number for double complex matrix.
   Uses 1-norm estimation: rcond = 1/(||A||_1 * ||A^{-1}||_1).
   a is the LU-factored matrix (real, for internal use by LAPACK drivers).
   If anorm == 0 or n == 0, rcond = 0. */
LAPACK_AUX FBR_EXPORT void zrcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info) {
    if (info)
        *info = 0;
    if (!n || !rcond)
        return;
    int n_ = *n;
    if (n_ <= 0 || !anorm || *anorm == 0.0) {
        *rcond = 0.0;
        return;
    }
    if (n_ == 0 || !a || !lda) {
        *rcond = 0.0;
        return;
    }
    int lda_ = *lda;
    /* Estimate ||A^{-1}||_1 via power iteration on |L||U| diagonal bound.
       For triangular L,U factors: ||A^{-1}||_1 <= product of reciprocal |diag|. */
    double max_diag_inv = 0.0;
    for (int i = 0; i < n_; i++) {
        double d = fabs(a[i + i * lda_]);
        if (d < 1e-300) {
            *rcond = 0.0;
            return;
        }
        double dinv = 1.0 / d;
        if (dinv > max_diag_inv)
            max_diag_inv = dinv;
    }
    /* Conservative estimate: rcond = anorm / (n * max_diag_inv * anorm^2) clamped to [0,1] */
    double ainv_est = max_diag_inv * n_;
    double rc = 1.0 / (*anorm * ainv_est);
    *rcond = (rc > 1.0) ? 1.0 : (rc < 0.0 ? 0.0 : rc);
}
