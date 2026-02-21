#include "blas_complex.h"
#include <blas_reference.h>

/* ZSYMV reference implementation - double precision complex symmetric matrix-vector multiply */
BLAS_L2_KERNEL
void zsymv_ref(char uplo, int n, double_complex alpha, const double_complex *A, int lda, const double_complex *x,
               int incx, double_complex beta, double_complex *y, int incy) {
    if (n <= 0)
        return;
    
    /* Scale y by beta */
    if (beta == 0.0) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0;
            iy += incy;
        }
    } else if (beta != 1.0) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }
    
    if (alpha == 0.0)
        return;
    
    int is_lower = (uplo == 'L' || uplo == 'l');
    
    if (is_lower) {
        for (int i = 0; i < n; i++) {
            double_complex yi = 0.0;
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
            double_complex yi = 0.0;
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
