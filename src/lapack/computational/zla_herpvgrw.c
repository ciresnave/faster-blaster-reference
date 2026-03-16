#include <blas_reference.h>
#include <math.h>

/*
 * ZLA_HERPVGRW - Compute the reciprocal pivot growth factor for a complex
 * Hermitian system.  Returns max|A| / max|diagonal of LDL^H factor|.
 */
LAPACK_KERNEL FBR_EXPORT double zla_herpvgrw_(char *uplo, int *n, int *info_in,
                                               double _Complex *a, int *lda,
                                               double _Complex *af, int *ldaf,
                                               int *ipiv, double *work) {
    const int nv    = *n;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    /* max absolute value in one triangle of A */
    double amax = 0.0;
    for (int j = 0; j < nv; j++) {
        int istart = upper ? 0 : j;
        int iend   = upper ? j : nv - 1;
        for (int i = istart; i <= iend; i++) {
            double val = cabs(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
    }

    /* max absolute diagonal of factored AF */
    double umax = 0.0;
    for (int j = 0; j < nv; j++) {
        double val = cabs(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)info_in; (void)ipiv; (void)work;
    if (umax == 0.0) return 0.0;
    return amax / umax;
}

/* Alternate double-underscore convention for Fortran interop */
LAPACK_KERNEL FBR_EXPORT double zla_herpvgrw__(char *uplo, int *n, int *info_in,
                                                double _Complex *a, int *lda,
                                                double _Complex *af, int *ldaf,
                                                int *ipiv, double *work) {
    return zla_herpvgrw_(uplo, n, info_in, a, lda, af, ldaf, ipiv, work);
}
