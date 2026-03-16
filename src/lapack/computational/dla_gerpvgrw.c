#include <blas_reference.h>
#include <math.h>

/*
 * DLA_GERPVGRW - Compute the reciprocal pivot growth factor for a
 * general matrix after LU factorization.
 * Returns: min_j( max_i|A[i,j]| / max_i|U[i,j]| )
 *
 * Note: Also exported as dla_gerpvgrw__ (double trailing underscore)
 * for compatibility with Fortran compilers that use this convention
 * for names containing underscores.
 */
static double dla_gerpvgrw_impl(int n, int ncols, double *a, int lda,
                                 double *af, int ldaf) {
    double rpvgrw = 1.0;
    for (int j = 0; j < ncols; j++) {
        double amax = 0.0, umax = 0.0;
        for (int i = 0; i < n; i++) {
            double ai = fabs(a[(size_t)j * (size_t)lda + (size_t)i]);
            if (ai > amax) { amax = ai; }
        }
        for (int i = 0; i <= j && i < n; i++) {
            double ui = fabs(af[(size_t)j * (size_t)ldaf + (size_t)i]);
            if (ui > umax) { umax = ui; }
        }
        if (umax == 0.0) { return 0.0; }
        double ratio = amax / umax;
        if (ratio < rpvgrw) { rpvgrw = ratio; }
    }
    return rpvgrw;
}

LAPACK_KERNEL FBR_EXPORT double dla_gerpvgrw_(int *n, int *ncols,
                                               double *a, int *lda,
                                               double *af, int *ldaf) {
    return dla_gerpvgrw_impl(*n, *ncols, a, *lda, af, *ldaf);
}

/* Double-underscore alias for Fortran compilers that use __ for names with _ */
LAPACK_KERNEL FBR_EXPORT double dla_gerpvgrw__(int *n, int *ncols,
                                                double *a, int *lda,
                                                double *af, int *ldaf) {
    return dla_gerpvgrw_impl(*n, *ncols, a, *lda, af, *ldaf);
}
