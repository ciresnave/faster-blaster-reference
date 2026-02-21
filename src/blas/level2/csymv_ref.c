#include "blas_complex.h"
#include <blas_reference.h>

/* CSYMV reference implementation - single precision complex symmetric matrix-vector multiply */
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
