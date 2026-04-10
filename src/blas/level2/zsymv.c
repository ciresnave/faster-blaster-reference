#include "blas_complex.h"
#include <blas_reference.h>

/**
 * @brief Reference implementation of ZSYMV (Complex double precision symmetric matrix-vector multiply)
 *
 * ZSYMV: y := alpha*A*x + beta*y where A is symmetric (NOT Hermitian)
 */
BLAS_L2_KERNEL
void zsymv_ref(char uplo, int n, double_complex alpha, const double_complex *A, int lda, const double_complex *x,
               int incx, double_complex beta, double_complex *y, int incy) {
    int is_lower;
    int x_start;
    int y_start;

    if (n <= 0)
        return;
    if (incx == 0 || incy == 0)
        return;

    is_lower = (uplo == 'L' || uplo == 'l');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    /* Scale y by beta */
    if (beta == 0.0) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0;
            iy += incy;
        }
    } else if (beta != 1.0) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }
    
    if (alpha == 0.0)
        return;

    if (is_lower) {
        for (int i = 0; i < n; i++) {
            double_complex yi = 0.0;
            for (int j = 0; j <= i; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[x_start + (j * incx)];
            }
            for (int j = i + 1; j < n; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[x_start + (j * incx)];
            }
            y[y_start + (i * incy)] += alpha * yi;
        }
    } else {
        for (int i = 0; i < n; i++) {
            double_complex yi = 0.0;
            for (int j = 0; j < i; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[x_start + (j * incx)];
            }
            for (int j = i; j < n; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[x_start + (j * incx)];
            }
            y[y_start + (i * incy)] += alpha * yi;
        }
    }
}

/* Fortran wrapper for backward compatibility */
BLAS_L2_KERNEL void zsymv_(char *uplo, int *n, double_complex *alpha, double_complex *a, int *lda, double_complex *x,
                           int *incx, double_complex *beta, double_complex *y, int *incy) {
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
            temp2 = 0;
            ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);
            for (i = 0; i < j; i++) {
                y[iy] += temp1 * a[i + j * (*lda)];
                temp2 += a[i + j * (*lda)] * x[ix];
                ix += *incx;
                iy += *incy;
            }
            y[jy] += temp1 * a[j + j * (*lda)] + (*alpha) * temp2;
            jx += *incx;
            jy += *incy;
        }
    } else {
        for (j = 0; j < *n; j++) {
            temp1 = (*alpha) * x[jx];
            temp2 = 0;
            y[jy] += temp1 * a[j + j * (*lda)];
            ix = jx + *incx;
            iy = jy + *incy;
            for (i = j + 1; i < *n; i++) {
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

