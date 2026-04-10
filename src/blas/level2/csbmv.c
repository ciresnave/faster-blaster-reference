/**
 * @file csbmv.c
 * @brief CSBMV - Complex single precision Symmetric Banded Matrix-Vector Multiply
 * y := alpha*A*x + beta*y where A is symmetric banded
 */

#include <blas_reference.h>

static float_complex symmetric_banded_entry_f(const float_complex *a, int lda, int k, int upper, int row, int col) {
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

    return csetf(0.0F, 0.0F);
}

BLAS_L2_KERNEL void csbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                              const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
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

        if (crealf(beta) == 0.0F && cimagf(beta) == 0.0F) {
            y[y_index] = csetf(0.0F, 0.0F);
        } else if (crealf(beta) != 1.0F || cimagf(beta) != 0.0F) {
            y[y_index] *= beta;
        }
    }

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    for (int row = 0; row < n; ++row) {
        int col_start = (row > k) ? (row - k) : 0;
        int col_end = ((row + k) < (n - 1)) ? (row + k) : (n - 1);
        int y_index = y_start + (row * incy);
        float_complex sum = csetf(0.0F, 0.0F);

        for (int col = col_start; col <= col_end; ++col) {
            int x_index = x_start + (col * incx);
            float_complex a_val = symmetric_banded_entry_f(a, lda, k, upper, row, col);

            sum += a_val * x[x_index];
        }

        y[y_index] += alpha * sum;
    }
}

/**
 * Complex single precision symmetric banded matrix-vector multiply (Fortran wrapper)
 */
void csbmv_(char *uplo, int *n, int *k, float_complex *alpha, float_complex *a, int *lda, float_complex *x, int *incx,
            float_complex *beta, float_complex *y, int *incy) {
    if (!uplo || !n || !k || !alpha || !a || !lda || !x || !incx || !beta || !y || !incy) {
        return;
    }
    csbmv_ref(*uplo, *n, *k, *alpha, a, *lda, x, *incx, *beta, y, *incy);
}

