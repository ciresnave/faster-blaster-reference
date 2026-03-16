#include <blas_reference.h>
#include <math.h>

/*
 * DLA_SYRPVGRW - Compute reciprocal pivot growth for double symmetric (non-Hermitian)
 * system. Returns max|A| / max|diagonal of LU|.
 */
LAPACK_KERNEL FBR_EXPORT double dla_syrpvgrw_(char *uplo, int *n, int *info_in,
                                               double *a, int *lda,
                                               double *af, int *ldaf,
                                               int *ipiv, double *work) {
    const int nv    = *n;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    double amax = 0.0;
    for (int j = 0; j < nv; j++) {
        int istart = upper ? 0 : j;
        int iend   = upper ? j : nv - 1;
        for (int i = istart; i <= iend; i++) {
            double val = fabs(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
    }

    double umax = 0.0;
    for (int j = 0; j < nv; j++) {
        double val = fabs(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)info_in; (void)ipiv; (void)work;
    if (umax == 0.0) return 0.0;
    return amax / umax;
}
