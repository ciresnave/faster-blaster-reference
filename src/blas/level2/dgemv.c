/**
 * @file dgemv.c
 * @brief Reference implementation of DGEMV (Double precision general matrix-vector multiply)
 *
 * DGEMV: y := alpha*A*x + beta*y (or A^T*x)
 */

#include <blas_reference.h>

/**
 * Double precision general matrix-vector multiply
 */
BLAS_L2_KERNEL
void dgemv_ref(char trans, int m, int n, double alpha, const double *A, int lda,
               const double *x, int incx, double beta, double *y, int incy) {
    int x_start;
    int y_start;

    if (m <= 0 || n <= 0 || incx == 0 || incy == 0) {
        return;
    }
    if (alpha == 0.0 && beta == 1.0) {
        return;
    }

    if (trans == 'N' || trans == 'n') {
        /* y := alpha*A*x + beta*y */

        y_start = (incy > 0) ? 0 : (1 - m) * incy;
        if (beta == 0.0) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                y[iy] = 0.0;
                iy += incy;
            }
        } else if (beta != 1.0) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                y[iy] *= beta;
                iy += incy;
            }
        }

        if (alpha == 0.0) {
            return;
        }

        x_start = (incx > 0) ? 0 : (1 - n) * incx;

        if (incx == 1) {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
                for (int j = 0; j < n; j++) {
                    sum += A[i + (j * lda)] * x[j];
                }
                y[iy] += alpha * sum;
                iy += incy;
            }
        } else {
            int iy = y_start;
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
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
        /* y := alpha*A^T*x + beta*y */

        y_start = (incy > 0) ? 0 : (1 - n) * incy;
        if (beta == 0.0) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                y[jy] = 0.0;
                jy += incy;
            }
        } else if (beta != 1.0) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                y[jy] *= beta;
                jy += incy;
            }
        }

        if (alpha == 0.0) {
            return;
        }

        x_start = (incx > 0) ? 0 : (1 - m) * incx;

        if (incx == 1) {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
                for (int i = 0; i < m; i++) {
                    sum += A[i + (j * lda)] * x[i];
                }
                y[jy] += alpha * sum;
                jy += incy;
            }
        } else {
            int jy = y_start;
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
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

