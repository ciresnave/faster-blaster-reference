#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* zhpr2 - Hermitian packed rank-2 update (complex double) */
BLAS_L2_KERNEL
void zhpr2_(char *uplo, int *n, double_complex *alpha, double_complex *x, int *incx, double_complex *y, int *incy,
            double_complex *ap) {
    int i, j, ix, iy, jx, jy, kk;
    double_complex temp1, temp2;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (*n == 0)
        return;
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    if (upper) {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        kk = 0;
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * (__real__(y[jy]) - __imag__(y[jy]) * 1.0i);
            temp2 = (__real__(*alpha) - __imag__(*alpha) * 1.0i) * (__real__(x[jx]) - __imag__(x[jx]) * 1.0i);
            ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
            for (i = 0; i <= j; i++) {
                ap[kk + i] += x[ix] * temp1 + y[iy] * temp2;
                ix += *incx;
                iy += *incy;
            }
            ap[kk + j] = __real__(ap[kk + j]) + 0.0 * 1.0i;
            jx += *incx;
            jy += *incy;
            kk += j + 1;
        }
    } else {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        kk = 0;
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * (__real__(y[jy]) - __imag__(y[jy]) * 1.0i);
            temp2 = (__real__(*alpha) - __imag__(*alpha) * 1.0i) * (__real__(x[jx]) - __imag__(x[jx]) * 1.0i);
            ap[kk] = __real__(ap[kk] + x[jx] * temp1 + y[jy] * temp2) + 0.0 * 1.0i;
            ix = jx + *incx;
            iy = jy + *incy;
            for (i = j + 1; i < *n; i++) {
                ap[kk + i - j] += x[ix] * temp1 + y[iy] * temp2;
                ix += *incx;
                iy += *incy;
            }
            jx += *incx;
            jy += *incy;
            kk += *n - j;
        }
    }
}
