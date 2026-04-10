/**
 * @file dger.c
 * @brief Reference implementation of DGER (Double precision outer product)
 *
 * DGER: A := alpha*x*y^T + A
 */

#include <blas_reference.h>

/**
 * Double precision outer product (rank-1 update)
 */
void dger_ref(int m, int n, double alpha, const double *x, int incx, const double *y, int incy,
              double *A, int lda) {
    int x_start;
    int y_index;

    if (m <= 0 || n <= 0 || incx == 0 || incy == 0) {
        return;
    }
    if (alpha == 0.0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - m) * incx;
    y_index = (incy > 0) ? 0 : (1 - n) * incy;

    for (int j = 0; j < n; j++) {
        double temp = alpha * y[y_index];
        int x_index = x_start;

        for (int i = 0; i < m; i++) {
            A[i + (j * lda)] += x[x_index] * temp;
            x_index += incx;
        }
        y_index += incy;
    }
}

