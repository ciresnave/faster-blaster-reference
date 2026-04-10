/**
 * @file dsymv.c
 * @brief Reference implementation of DSYMV (Double precision symmetric matrix-vector multiply)
 *
 * DSYMV: y := alpha*A*x + beta*y (double precision)
 */

#include <blas_reference.h>

/**
 * Double precision symmetric matrix-vector multiply
 */
BLAS_L2_KERNEL
void dsymv_ref(char uplo, int n, double alpha, const double *A, int lda, const double *x, int incx, double beta,
               double *y, int incy) {
    int is_lower;
    int x_start;
    int y_start;

    if (n <= 0) {
        return;
    }
    if (incx == 0 || incy == 0) {
        return;
    }
    if (alpha == 0.0 && beta == 1.0) {
        return;
    }

    is_lower = (uplo == 'L' || uplo == 'l');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    /* Scale y by beta */
    if (beta == 0.0) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] = 0.0;
            iy += incy;
        }
    } else if (beta != 1.0) {
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            y[iy] *= beta;
            iy += incy;
        }
    }

    if (alpha == 0.0) {
        return;
    }

    if (is_lower) {
        /* Lower triangle: compute y = alpha*A*x + y
         * A is stored as lower triangle: A[i,j] for i >= j
         * For symmetric matrix, A[i,j] = A[j,i]
         */
        for (int i = 0; i < n; i++) {
            double yi = 0.0;

            /* Diagonal and lower part: A[i,j] where j <= i */
            for (int j = 0; j <= i; j++) {
                int x_index = x_start + (j * incx);
                yi += A[(size_t)i + ((size_t)j * (size_t)lda)] * x[x_index];
            }

            /* Upper part via symmetry: A[i,j] = A[j,i] where j > i */
            for (int j = i + 1; j < n; j++) {
                int x_index = x_start + (j * incx);
                yi += A[(size_t)j + ((size_t)i * (size_t)lda)] * x[x_index];
            }

            y[y_start + (i * incy)] += alpha * yi;
        }
    } else {
        /* Upper triangle: compute y = alpha*A*x + y
         * A is stored as upper triangle: A[i,j] for i <= j
         * For symmetric matrix, A[i,j] = A[j,i]
         */
        for (int i = 0; i < n; i++) {
            double yi = 0.0;

            /* Lower part via symmetry: A[i,j] = A[j,i] where j < i */
            for (int j = 0; j < i; j++) {
                int x_index = x_start + (j * incx);
                yi += A[(size_t)j + ((size_t)i * (size_t)lda)] * x[x_index];
            }

            /* Diagonal and upper part: A[i,j] where j >= i */
            for (int j = i; j < n; j++) {
                int x_index = x_start + (j * incx);
                yi += A[(size_t)i + ((size_t)j * (size_t)lda)] * x[x_index];
            }

            y[y_start + (i * incy)] += alpha * yi;
        }
    }
}

