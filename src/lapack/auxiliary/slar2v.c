#include <blas_reference.h>
/* SLAR2V: Apply N plane rotations from both sides to vector pairs (x,y).
 * For each i: x[i] =  c[i]*x[i] + s[i]*y[i]
 *             y[i] = -s[i]*x[i] + c[i]*y[i]  (c = cos, s = sin) */
LAPACK_AUX FBR_EXPORT void slar2v_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
    int nn  = *n;
    int ix  = *incx;
    int iy  = *incy;
    int ic  = *incc;
    for (int i = 0; i < nn; i++) {
        float ci  = c[i * ic];
        float si  = s[i * ic];
        float xi  = x[i * ix];
        float yi  = y[i * iy];
        x[i * ix] =  ci * xi + si * yi;
        y[i * iy] = -si * xi + ci * yi;
    }
}

/* slar2v: no-underscore C alias for Fortran-convention slar2v_ */
FBR_EXPORT void slar2v(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
    slar2v_(n, x, incx, y, incy, c, s, incc);
}
