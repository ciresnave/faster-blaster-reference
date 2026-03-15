#include <blas_reference.h>
/* DLAR2V: Apply N plane rotations from both sides to vector pairs (x,y).
 * For each i: x[i] =  c[i]*x[i] + s[i]*y[i]
 *             y[i] = -s[i]*x[i] + c[i]*y[i]  (c = cos, s = sin) */
LAPACK_AUX FBR_EXPORT void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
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

/* dlar2v: no-underscore C alias for Fortran-convention dlar2v_ */
FBR_EXPORT void dlar2v(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
    dlar2v_(n, x, incx, y, incy, c, s, incc);
}
