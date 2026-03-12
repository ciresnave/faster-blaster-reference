/* clar2v - Apply a vector of plane rotations with real cosines to complex vectors */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void clar2v_(int *n, float _Complex *x, float _Complex *y,
                        float _Complex *z, int *incx, float *c,
                        float _Complex *s, int *incc) {
    (void)n; (void)x; (void)y; (void)z; (void)incx; (void)c; (void)s; (void)incc;
    /* stub: applies 2x2 rotation [c s; -conj(s) c] to (x,y) with off-diagonal z */
}

/* clar2v: no-underscore C alias for Fortran-convention clar2v_ */
FBR_EXPORT void clar2v(int *n, float _Complex *x, float _Complex *y, float _Complex *z,
            int *incx, float *c, float _Complex *s, int *incc) {
    clar2v_(n, x, y, z, incx, c, s, incc);
}
