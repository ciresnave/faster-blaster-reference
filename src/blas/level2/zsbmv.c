/**
 * @file zsbmv.c
 * @brief ZSBMV - Complex double precision Symmetric Banded Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric banded
 */

#include <blas_reference.h>

static double_complex symmetric_banded_entry_d(const double_complex *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return cset(0.0, 0.0);
}

BLAS_L2_KERNEL void zsbmv_ref(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                              const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int upper;
    int x_start;
    int y_start;

    if (n <= 0 || k < 0 || lda < (k + 1) || incx == 0 || incy == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        int y_index = y_start + (row * incy);

        if (creal(beta) == 0.0 && cimag(beta) == 0.0) {
            y[y_index] = cset(0.0, 0.0);
        } else if (creal(beta) != 1.0 || cimag(beta) != 0.0) {
            y[y_index] *= beta;
        }
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    for (int row = 0; row < n; ++row) {
        int col_start = (row > k) ? (row - k) : 0;
        int col_end = ((row + k) < (n - 1)) ? (row + k) : (n - 1);
        int y_index = y_start + (row * incy);
        double_complex sum = cset(0.0, 0.0);

        for (int col = col_start; col <= col_end; ++col) {
            int x_index = x_start + (col * incx);
            double_complex a_val = symmetric_banded_entry_d(a, lda, k, upper, row, col);

            sum += a_val * x[x_index];
        }

        y[y_index] += alpha * sum;
    }
}

/**
 * Complex double precision symmetric banded matrix-vector multiply (Fortran wrapper)
 */
void zsbmv_(char *uplo, int *n, int *k, double_complex *alpha, double_complex *a, int *lda, double_complex *x,
            int *incx, double_complex *beta, double_complex *y, int *incy) {
    if (!uplo || !n || !k || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy) {
        return;
    }
    zsbmv_ref(*uplo, *n, *k, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

