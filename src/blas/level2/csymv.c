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
    if (beta == 0.0F) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0F;
            iy += incy;
        }
    } else if (beta != 1.0F) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }
    
    if (alpha == 0.0F)
        return;

    if (is_lower) {
        for (int i = 0; i < n; i++) {
            float_complex yi = 0.0F;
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
            float_complex yi = 0.0F;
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
