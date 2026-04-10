/**
 * @file ssyr2.c
 * @brief Reference implementation of SSYR2 (Symmetric rank-2 update)
 *
 * SSYR2: A := alpha*x*y^T + alpha*y*x^T + A where A is symmetric
 */

#include <blas_reference.h>

void ssyr2_ref(char uplo, int n, float alpha, const float *x, int incx,
               const float *y, int incy, float *A, int lda) {
    int x_start;
    int y_start;
    int is_lower = (uplo == 'L' || uplo == 'l');

    if (n <= 0 || alpha == 0.0F || incx == 0 || incy == 0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (is_lower) {
        /* Lower triangle: update A[i,j] for i >= j */
        for (int j = 0; j < n; j++) {
            int jx = x_start + (j * incx);
            int jy = y_start + (j * incy);
            float xj = alpha * x[jx];
            float yj = alpha * y[jy];

            for (int i = j; i < n; i++) {
                int ix = x_start + (i * incx);
                int iy = y_start + (i * incy);

                A[i + (j * lda)] += (x[ix] * yj) + (y[iy] * xj);
            }
        }
    } else {
        /* Upper triangle: update A[i,j] for i <= j */
        for (int j = 0; j < n; j++) {
            int jx = x_start + (j * incx);
            int jy = y_start + (j * incy);
            float xj = alpha * x[jx];
            float yj = alpha * y[jy];

            for (int i = 0; i <= j; i++) {
                int ix = x_start + (i * incx);
                int iy = y_start + (i * incy);

                A[i + (j * lda)] += (x[ix] * yj) + (y[iy] * xj);
            }
        }
    }
}

