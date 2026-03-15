/* zlar2v - Apply a vector of plane rotations with real cosines to double complex vectors */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlar2v_(int *n, double _Complex *x, double _Complex *y,
                        double _Complex *z, int *incx, double *c,
                        double _Complex *s, int *incc) {
    (void)n; (void)x; (void)y; (void)z; (void)incx; (void)c; (void)s; (void)incc;
    /* stub: applies 2x2 rotation [c s; -conj(s) c] to (x,y) with off-diagonal z */
}

/* zlar2v: no-underscore C alias for Fortran-convention zlar2v_ */
FBR_EXPORT void zlar2v(int *n, double _Complex *x, double _Complex *y, double _Complex *z,
            int *incx, double *c, double _Complex *s, int *incc) {
    zlar2v_(n, x, y, z, incx, c, s, incc);
}
