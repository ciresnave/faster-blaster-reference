/**
 * @file sgemv.c
 * @brief Reference implementation of SGEMV (Single precision general matrix-vector multiply)
 *
 * SGEMV: y := alpha*A*x + beta*y (or A^T*x or A^H*x)
 *
 * y[i] = alpha * sum_j(A[i,j] * x[j]) + beta * y[i]
 * or with transpose:
 * y[j] = alpha * sum_i(A[i,j] * x[i]) + beta * y[j]
 */

#include <blas_reference.h>
/**
 * Single precision general matrix-vector multiply
 *
 * @param trans Transpose: 'N', 'T', 'C' (no, transpose, conjugate transpose)
 * @param m Number of rows in A
 * @param n Number of columns in A
 * @param alpha Scalar multiplier for A*x
 * @param A Matrix A (m x n, stored column-major)
 * @param lda Leading dimension of A (>= m)
 * @param x Input vector (n elements if trans='N', m if trans='T'/'C')
 * @param incx Stride for x
 * @param beta Scalar multiplier for y
 * @param y Output vector (m elements if trans='N', n if trans='T'/'C')
 * @param incy Stride for y
 */
__attribute__((noinline)) void sgemv_ref(char trans, int m, int n, float alpha, const float *A, int lda, const float *x,
                                         int incx, float beta, float *y, int incy) {
    int x_start;
    int y_start;

    if (m <= 0 || n <= 0 || incx == 0 || incy == 0) {
        return;
    }
    if (alpha == 0.0F && beta == 1.0F) {
        return;
    }

    if (trans == 'N' || trans == 'n') {
        /* y := alpha*A*x + beta*y */

        /* Scale y by beta */
        y_start = (incy > 0) ? 0 : (1 - m) * incy;
        if (beta == 0.0F) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                y[iy] = 0.0F;
                iy += incy;
            }
        } else if (beta != 1.0F) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                y[iy] *= beta;
                iy += incy;
            }
        }

        if (alpha == 0.0F) {
            return;
        }

        x_start = (incx > 0) ? 0 : (1 - n) * incx;

        /* Compute alpha*A*x */
        if (incx == 1) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                float sum = 0.0F;
                for (int j = 0; j < n; j++) {
                    sum += A[i + (j * lda)] * x[j];
                }
                y[iy] += alpha * sum;
                iy += incy;
            }
        } else {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                float sum = 0.0F;
                int jx = x_start;
                for (int j = 0; j < n; j++) {
                    sum += A[i + (j * lda)] * x[jx];
                    jx += incx;
                }
                y[iy] += alpha * sum;
                iy += incy;
            }
        }
    } else {
        /* y := alpha*A^T*x + beta*y (or A^H for complex) */

        /* Scale y by beta */
        y_start = (incy > 0) ? 0 : (1 - n) * incy;
        if (beta == 0.0F) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                y[jy] = 0.0F;
                jy += incy;
            }
        } else if (beta != 1.0F) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                y[jy] *= beta;
                jy += incy;
            }
        }

        if (alpha == 0.0F) {
            return;
        }

        x_start = (incx > 0) ? 0 : (1 - m) * incx;

        /* Compute alpha*A^T*x */
        if (incx == 1) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                float sum = 0.0F;
                for (int i = 0; i < m; i++) {
                    sum += A[i + (j * lda)] * x[i];
                }
                y[jy] += alpha * sum;
                jy += incy;
            }
        } else {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                float sum = 0.0F;
                int ix = x_start;
                for (int i = 0; i < m; i++) {
                    sum += A[i + (j * lda)] * x[ix];
                    ix += incx;
                }
                y[jy] += alpha * sum;
                jy += incy;
            }
        }
    }
}

