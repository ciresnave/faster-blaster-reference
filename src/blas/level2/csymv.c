#include "blas_complex.h"
#include <blas_reference.h>

/**
 * @brief Reference implementation of CSYMV (Complex single precision symmetric matrix-vector multiply)
 *
 * CSYMV: y := alpha*A*x + beta*y where A is symmetric (NOT Hermitian)
 */
BLAS_L2_KERNEL
void csymv_ref(char uplo, int n, float_complex alpha, const float_complex *A, int lda, const float_complex *x,
               int incx, float_complex beta, float_complex *y, int incy) {
    if (n <= 0)
        return;
    
    /* Scale y by beta */
    if (beta == 0.0F) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0F;
            iy += incy;
        }
    } else if (beta != 1.0F) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }
    
    if (alpha == 0.0F)
        return;
    
    int is_lower = (uplo == 'L' || uplo == 'l');
    
    if (is_lower) {
        for (int i = 0; i < n; i++) {
            float_complex yi = 0.0F;
            for (int j = 0; j <= i; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            for (int j = i + 1; j < n; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            y[(size_t)i * (size_t)incy] += alpha * yi;
        }
    } else {
        for (int i = 0; i < n; i++) {
            float_complex yi = 0.0F;
            for (int j = 0; j < i; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            for (int j = i; j < n; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            y[(size_t)i * (size_t)incy] += alpha * yi;
        }
    }
}

/* Fortran wrapper for backward compatibility */
BLAS_L2_KERNEL void csymv_(char *uplo, int *n, float_complex *alpha, float_complex *a, int *lda, float_complex *x,
                           int *incx, float_complex *beta, float_complex *y, int *incy) {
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

