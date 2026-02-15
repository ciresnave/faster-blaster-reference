#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* chemv - Hermitian matrix-vector multiply (complex single) */
BLAS_L2_KERNEL
void chemv_(char *uplo, int *n, float_complex *alpha, float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy) {
    int i, j, ix, iy, jx, jy;
    float_complex temp1, temp2;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (*n == 0)
        return;
    if (__real__(*beta) != 1.0f || __imag__(*beta) != 0.0f) {
        iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (i = 0; i < *n; i++) {
            y[iy] *= (*beta);
            iy += *incy;
        }
    }
    if (__real__(*alpha) == 0.0f && __imag__(*alpha) == 0.0f)
        return;
    jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
    jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
    if (upper) {
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = (0.0f + 1.0fi * 0.0f);
            ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
            for (i = 0; i < j; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0fi) * x[ix];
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
            temp2 = (0.0f + 1.0fi * 0.0f);
            y[jy] += temp1 * __real__(a[j + j * (*lda)]);
            ix = jx + *incx;
            iy = jy + *incy;
            for (i = j + 1; i < *n; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += (__real__(a[i + j * (*lda)]) - __imag__(a[i + j * (*lda)]) * 1.0fi) * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    }
}
