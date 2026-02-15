/**
 * @file ssymv.c
 * @brief Reference implementation of SSYMV (Single precision symmetric matrix-vector multiply)
 *
 * SSYMV: y := alpha*A*x + beta*y where A is symmetric
 */

#include <blas_reference.h>

/**
 * Single precision symmetric matrix-vector multiply
 *
 * @param uplo 'U'/'L' - upper or lower triangle stored
 * @param n Dimension of A
 * @param alpha Scalar
 * @param A Symmetric matrix (n x n)
 * @param lda Leading dimension
 * @param x Vector x
 * @param incx Stride
 * @param beta Scalar
 * @param y Vector y (in-out)
 * @param incy Stride
 */
BLAS_L2_KERNEL
void ssymv_ref(char uplo, int n, float alpha, const float *A, int lda,
               const float *x, int incx, float beta, float *y, int incy) {
    
    if (n <= 0) return;
    if (alpha == 0.0F && beta == 1.0F) return;
    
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
    
    if (alpha == 0.0F) return;
    
    int is_lower = (uplo == 'L' || uplo == 'l');
    
    if (is_lower) {
        /* Lower triangle: compute y = alpha*A*x + y
         * A is stored as lower triangle: A[i,j] for i >= j
         * For symmetric matrix, A[i,j] = A[j,i]
         */
        for (int i = 0; i < n; i++) {
            float yi = 0.0F;
            
            /* Diagonal and lower part: A[i,j] where j <= i */
            for (int j = 0; j <= i; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            
            /* Upper part via symmetry: A[i,j] = A[j,i] where j > i */
            for (int j = i + 1; j < n; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            
            y[(size_t)i * (size_t)incy] += alpha * yi;
        }
    } else {
        /* Upper triangle: compute y = alpha*A*x + y
         * A is stored as upper triangle: A[i,j] for i <= j
         * For symmetric matrix, A[i,j] = A[j,i]
         */
        for (int i = 0; i < n; i++) {
            float yi = 0.0F;
            
            /* Lower part via symmetry: A[i,j] = A[j,i] where j < i */
            for (int j = 0; j < i; j++) {
                yi += A[(size_t)j + (size_t)i * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            
            /* Diagonal and upper part: A[i,j] where j >= i */
            for (int j = i; j < n; j++) {
                yi += A[(size_t)i + (size_t)j * (size_t)lda] * x[(size_t)j * (size_t)incx];
            }
            
            y[(size_t)i * (size_t)incy] += alpha * yi;
        }
    }
}
