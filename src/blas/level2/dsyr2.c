/**
 * @file dsyr2.c
 * @brief Reference implementation of DSYR2 (Double precision symmetric rank-2 update)
 */

#include <blas_reference.h>

void dsyr2_ref(char uplo, int n, double alpha, const double *x, int incx,
               const double *y, int incy, double *A, int lda) {
    int x_start;
    int y_start;
    int is_lower = (uplo == 'L' || uplo == 'l');

    if (n <= 0 || alpha == 0.0 || incx == 0 || incy == 0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (is_lower) {
        for (int j = 0; j < n; j++) {
            int jx = x_start + (j * incx);
            int jy = y_start + (j * incy);
            double xj = alpha * x[jx];
            double yj = alpha * y[jy];

            for (int i = j; i < n; i++) {
                int ix = x_start + (i * incx);
                int iy = y_start + (i * incy);

                A[i + (j * lda)] += (x[ix] * yj) + (y[iy] * xj);
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            int jx = x_start + (j * incx);
            int jy = y_start + (j * incy);
            double xj = alpha * x[jx];
            double yj = alpha * y[jy];

            for (int i = 0; i <= j; i++) {
                int ix = x_start + (i * incx);
                int iy = y_start + (i * incy);

                A[i + (j * lda)] += (x[ix] * yj) + (y[iy] * xj);
            }
        }
    }
}

