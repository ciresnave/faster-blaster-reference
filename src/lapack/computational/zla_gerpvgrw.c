#include <blas_reference.h>
#include <math.h>

/* ZLA_GERPVGRW - Reciprocal pivot growth for double complex general LU. */
LAPACK_KERNEL FBR_EXPORT double zla_gerpvgrw_(int *n, int *ncols, double _Complex *a,
                                               int *lda, double _Complex *af, int *ldaf) {
    const int nv    = *n;
    const int nc    = *ncols;
    const int ldav  = *lda;
    const int ldafv = *ldaf;

    double rpvgrw = 1.0;
    for (int j = 0; j < nc; j++) {
        double amax = 0.0, umax = 0.0;
        for (int i = 0; i < nv; i++) {
            double v = cabs(a[(size_t)j * (size_t)ldav + (size_t)i]);
            if (v > amax) amax = v;
        }
        for (int i = 0; i <= j && i < nv; i++) {
            double v = cabs(af[(size_t)j * (size_t)ldafv + (size_t)i]);
            if (v > umax) umax = v;
        }
        if (umax != 0.0) {
            double ratio = amax / umax;
            if (ratio < rpvgrw) rpvgrw = ratio;
        }
    }
    return rpvgrw;
}

/* Fortran double-underscore variant */
LAPACK_KERNEL FBR_EXPORT double zla_gerpvgrw__(int *n, int *ncols, double _Complex *a,
                                                int *lda, double _Complex *af, int *ldaf) {
    return zla_gerpvgrw_(n, ncols, a, lda, af, ldaf);
}
