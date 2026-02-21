#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* csbmv - Symmetric banded matrix-vector multiply (complex single) */
BLAS_L2_KERNEL
void csbmv_(char *uplo, int *n, int *k, float_complex *alpha, float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy) {
    int i, j, ix, iy, jx, jy, kx, ky;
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
    if (upper) {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = (0.0f + I * 0.0f);
            int m = (*k < j) ? *k : j;
            ix = jx - m * (*incx);
            iy = jy - m * (*incy);
            for (i = j - m; i < j; i++) {
                y[iy] += temp1 * a[*k + i - j + j * (*lda)];
                temp2 += a[*k + i - j + j * (*lda)] * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += temp1 * a[*k + j * (*lda)] + (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    } else {
        jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
        jy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = (0.0f + I * 0.0f);
            y[jy] += temp1 * a[j * (*lda)];
            int m = (*n - j - 1 < *k) ? *n - j - 1 : *k;
            ix = jx + *incx;
            iy = jy + *incy;
            for (i = 1; i <= m; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += a[i + j * (*lda)] * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    }
}

