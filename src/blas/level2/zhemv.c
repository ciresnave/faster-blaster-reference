#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* zhemv - Hermitian matrix-vector multiply (complex double) */
BLAS_L2_KERNEL
void zhemv_(char *uplo, int *n, double_complex *alpha, double_complex *a, int *lda, double_complex *x, int *incx,
            double_complex *beta, double_complex *y, int *incy) {
    int i, j, ix, iy, jx, jy;
    double_complex temp1, temp2;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (*n == 0)
        return;
    if (__real__(*beta) != 1.0 || __imag__(*beta) != 0.0) {
        iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (i = 0; i < *n; i++) {
            y[iy] *= (*beta);
            iy += *incy;
        }
    }
    if (__real__(*alpha) == 0.0 && __imag__(*alpha) == 0.0)
        return;
    jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
    jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
    if (upper) {
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = (0.0 + 1.0i * 0.0);
            ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
            for (i = 0; i < j; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0i) * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += temp1 * __real__(a[j + j * (*lda)]) + (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    } else {
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = (0.0 + 1.0i * 0.0);
            y[jy] += temp1 * __real__(a[j + j * (*lda)]);
            ix = jx + *incx;
            iy = jy + *incy;
            for (i = j + 1; i < *n; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0i) * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    }
}
