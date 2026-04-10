/**
 * @file chbmv.c
 * @brief Reference implementation of CHBMV (Complex single precision Hermitian banded matrix-vector)
 *
 * CHBMV: y := alpha*A*x + beta*y where A is Hermitian banded
 */
#include <blas_reference.h>

void chbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda, const float_complex *x,
               int incx, float_complex beta, float_complex *y, int incy) {
    int upper;
    int x_start;
    int y_start;

    if (n <= 0 || k < 0 || incx == 0 || incy == 0) {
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

    if (upper) {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            float_complex temp1 = alpha * x[x_col_index];
            float_complex temp2 = csetf(0.0F, 0.0F);
            int row_start = (col > k) ? (col - k) : 0;
            int x_row_index = x_start + (row_start * incx);
            int y_row_index = y_start + (row_start * incy);
            int band_row = k - (col - row_start);

            for (int row = row_start; row < col; ++row) {
                float_complex a_val = a[band_row + (col * lda)];
                y[y_row_index] += temp1 * a_val;
                temp2 += conjf(a_val) * x[x_row_index];
                ++band_row;
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += (temp1 * csetf(crealf(a[k + (col * lda)]), 0.0F)) + (alpha * temp2);
        }
    } else {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            float_complex temp1 = alpha * x[x_col_index];
            float_complex temp2 = csetf(0.0F, 0.0F);
            int row_end = ((col + k) < (n - 1)) ? (col + k) : (n - 1);
            int x_row_index = x_col_index + incx;
            int y_row_index = y_col_index + incy;
            int band_row = 1;

            y[y_col_index] += temp1 * csetf(crealf(a[col * lda]), 0.0F);

            for (int row = col + 1; row <= row_end; ++row) {
                float_complex a_val = a[band_row + (col * lda)];
                y[y_row_index] += temp1 * a_val;
                temp2 += conjf(a_val) * x[x_row_index];
                ++band_row;
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += alpha * temp2;
        }
    }
}
