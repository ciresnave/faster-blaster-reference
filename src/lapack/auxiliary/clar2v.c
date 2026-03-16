/* clar2v - Apply a vector of plane rotations with real cosines to complex vectors */
#include <blas_reference.h>

/* Applies 2x2 Hermitian rotations to pairs (x,y) with off-diagonal z:
   x(i) := c(i)*x(i) + s(i)*conj(z(i))
   y(i) := c(i)*y(i) + conj(s(i))*z(i)
   z(i) := c(i)*z(i) - s(i)*x(i)  [using old x(i)] */
LAPACK_AUX FBR_EXPORT void clar2v_(int *n, float _Complex *x, float _Complex *y,
                        float _Complex *z, int *incx, float *c,
                        float _Complex *s, int *incc) {
    int nn = *n, ix = *incx, ic = *incc;
    for (int i = 0; i < nn; i++) {
        float _Complex xi = x[i * ix];
        float _Complex yi = y[i * ix];
        float _Complex zi = z[i * ix];
        float ci = c[i * ic];
        float _Complex si = s[i * ic];
        x[i * ix] = ci * xi + si * conjf(zi);
        y[i * ix] = ci * yi + conjf(si) * zi;
        z[i * ix] = ci * zi - si * xi;
    }
}

/* clar2v: no-underscore C alias for Fortran-convention clar2v_ */
FBR_EXPORT void clar2v(int *n, float _Complex *x, float _Complex *y, float _Complex *z,
            int *incx, float *c, float _Complex *s, int *incc) {
    clar2v_(n, x, y, z, incx, c, s, incc);
}
