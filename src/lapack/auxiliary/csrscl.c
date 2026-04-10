#include <blas_reference.h>

/**
 * @brief CSRSCL - Apply a sequence of Givens rotations to vector pair (x, y).
 * For each i: x[i] =  c[i]*x[i] + s[i]*y[i]
 *             y[i] = -s[i]*x[i] + c[i]*y[i]
 */
LAPACK_AUX FBR_EXPORT void csrscl_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
    int nn = *n;
    int ix = *incx, iy = *incy, ic = *incc;
    for (int i = 0; i < nn; i++) {
        float ci = c[i * ic];
        float si = s[i * ic];
        float xi = x[i * ix];
        float yi = y[i * iy];
        x[i * ix] =  ci * xi + si * yi;
        y[i * iy] = -si * xi + ci * yi;
    }
}

