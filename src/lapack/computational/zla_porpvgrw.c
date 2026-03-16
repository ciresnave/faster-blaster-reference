#include <blas_reference.h>
#include <math.h>

/*
 * ZLA_PORPVGRW - Compute the reciprocal pivot growth factor for a complex
 * Hermitian positive-definite system.  Returns max|A| / max|U|.
 */
LAPACK_KERNEL FBR_EXPORT double zla_porpvgrw_(char *uplo, int *ncols,
                                               double _Complex *a, int *lda,
                                               double _Complex *af, int *ldaf,
                                               double *work) {
    const int ncv   = *ncols;
    const int ldav  = *lda;
    const int ldafv = *ldaf;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    double amax = 0.0;
    for (int j = 0; j < ncv; j++) {
        int istart = upper ? 0 : j;
        int iend   = upper ? j : ncv - 1;
        for (int i = istart; i <= iend; i++) {
            double val = cabs(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
        /* Also mirror half */
        istart = upper ? j : 0;
        iend   = upper ? ncv - 1 : j;
        for (int i = istart; i <= iend; i++) {
            double val = cabs(a[(size_t)i * (size_t)ldav + (size_t)j]);
            if (val > amax) amax = val;
        }
    }

    double umax = 0.0;
    for (int j = 0; j < ncv; j++) {
        double val = cabs(af[(size_t)j * (size_t)ldafv + (size_t)j]);
        if (val > umax) umax = val;
    }

    (void)work;
    if (umax == 0.0) return 0.0;
    return amax / umax;
}

/* Alternate double-underscore convention for Fortran interop */
LAPACK_KERNEL FBR_EXPORT double zla_porpvgrw__(char *uplo, int *ncols,
                                                double _Complex *a, int *lda,
                                                double _Complex *af, int *ldaf,
                                                double *work) {
    return zla_porpvgrw_(uplo, ncols, a, lda, af, ldaf, work);
}
