/* zlar2v - Apply a vector of plane rotations with real cosines to double complex vectors */
#include <blas_reference.h>

/* Applies 2x2 Hermitian rotations to pairs (x,y) with off-diagonal z:
   x(i) := c(i)*x(i) + s(i)*conj(z(i))
   y(i) := c(i)*y(i) + conj(s(i))*z(i)
   z(i) := c(i)*z(i) - s(i)*x(i)  [using old x(i)] */
LAPACK_AUX FBR_EXPORT void zlar2v_(int *n, double _Complex *x, double _Complex *y,
                        double _Complex *z, int *incx, double *c,
                        double _Complex *s, int *incc) {
    int nn = *n, ix = *incx, ic = *incc;
    for (int i = 0; i < nn; i++) {
        double _Complex xi = x[i * ix];
        double _Complex yi = y[i * ix];
        double _Complex zi = z[i * ix];
        double ci = c[i * ic];
        double _Complex si = s[i * ic];
        x[i * ix] = ci * xi + si * conj(zi);
        y[i * ix] = ci * yi + conj(si) * zi;
        z[i * ix] = ci * zi - si * xi;
    }
}

/* zlar2v: no-underscore C alias for Fortran-convention zlar2v_ */
FBR_EXPORT void zlar2v(int *n, double _Complex *x, double _Complex *y, double _Complex *z,
            int *incx, double *c, double _Complex *s, int *incc) {
    zlar2v_(n, x, y, z, incx, c, s, incc);
}
