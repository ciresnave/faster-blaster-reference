/**
 * @file ssyr.c
 * @brief Reference implementation of SSYR (Single precision symmetric rank-1 update)
 *
 * SSYR: A := alpha*x*x^T + A where A is symmetric
 *
 * Only the upper or lower triangle is used/updated
 */

#include <blas_reference.h>

/**
 * Single precision symmetric rank-1 update
 *
 * @param uplo 'U'/'L' - upper or lower triangle
 * @param n Dimension of A
 * @param alpha Scalar
 * @param x Vector x (n elements)
 * @param incx Stride for x
 * @param A Symmetric matrix (n x n, column-major)
 * @param lda Leading dimension
 */
void ssyr_ref(char uplo, int n, float alpha, const float *x, int incx, float *A, int lda) {
    int is_lower;
    int x_start;

    if (n <= 0 || incx == 0) {
        return;
    }
    if (alpha == 0.0F) {
        return;
    }

    is_lower = (uplo == 'L' || uplo == 'l');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    if (is_lower) {
        /* Lower triangle: A := alpha*x*x^T + A
         * Store only A[i,j] for i >= j
         */
        for (int j = 0; j < n; j++) {
            float xj = alpha * x[x_start + (j * incx)];
            for (int i = j; i < n; i++) {
                A[(size_t)i + ((size_t)j * (size_t)lda)] += x[x_start + (i * incx)] * xj;
            }
        }
    } else {
        /* Upper triangle: A := alpha*x*x^T + A
         * Store only A[i,j] for i <= j
         */
        for (int j = 0; j < n; j++) {
            float xj = alpha * x[x_start + (j * incx)];
            for (int i = 0; i <= j; i++) {
                A[(size_t)i + ((size_t)j * (size_t)lda)] += x[x_start + (i * incx)] * xj;
            }
        }
    }
}

