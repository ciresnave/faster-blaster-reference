#include <blas_reference.h>
#include <math.h>

/*
 * DLA_PORPVGRW - Compute the reciprocal pivot growth factor for a
 * positive definite matrix after Cholesky factorization.
 * Returns: max_j|A[j,j]| / max_j|U[j,j]|
 */
LAPACK_KERNEL FBR_EXPORT double dla_porpvgrw_(char *uplo, int *ncols,
                                               double *a, int *lda,
                                               double *af, int *ldaf,
                                               double *work) {
    const int nv = *ncols;
    const int ldav = *lda;
    const int ldafv = *ldaf;
    (void)uplo; (void)work;

    double amax = 0.0, umax = 0.0;
    for (int j = 0; j < nv; j++) {
        double ai = fabs(a[(size_t)j * (size_t)ldav + (size_t)j]);  /* diagonal of A */
        double ui = fabs(af[(size_t)j * (size_t)ldafv + (size_t)j]); /* diagonal of U */
        if (ai > amax) { amax = ai; }
        if (ui > umax) { umax = ui; }
    }
    return (umax > 0.0) ? amax / umax : 0.0;
}
