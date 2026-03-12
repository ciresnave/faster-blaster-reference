#include <blas_reference.h>
/* ZDRSCL: Apply N plane rotations to double-precision vector pairs (x,y).
 * For each i: x[i] =  c[i]*x[i] + s[i]*y[i]
 *             y[i] = -s[i]*x[i] + c[i]*y[i]  (c = cos, s = sin, real scalars) */
LAPACK_AUX FBR_EXPORT void zdrscl_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
    int nn  = *n;
    int ix  = *incx;
    int iy  = *incy;
    int ic  = *incc;
    for (int i = 0; i < nn; i++) {
        double ci  = c[i * ic];
        double si  = s[i * ic];
        double xi  = x[i * ix];
        double yi  = y[i * iy];
        x[i * ix] =  ci * xi + si * yi;
        y[i * iy] = -si * xi + ci * yi;
    }
}

/* zdrscl: no-underscore C alias for Fortran-convention zdrscl_ */
FBR_EXPORT void zdrscl(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
    zdrscl_(n, x, incx, y, incy, c, s, incc);
}
