/**
 * @file chpmv.c
 * @brief Reference implementation of CHPMV (Complex single Hermitian packed MV)
 *
 * CHPMV: y := alpha*A*x + beta*y where A is Hermitian packed
 */
#include <blas_reference.h>

void chpmv_ref(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x, int incx,
               float_complex beta, float_complex *y, int incy) {
    int upper;
    int x_start;
    int y_start;
    int kk;

    if (n <= 0 || incx == 0 || incy == 0) {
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

    kk = 0;
    if (upper) {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            float_complex temp1 = alpha * x[x_col_index];
            float_complex temp2 = csetf(0.0F, 0.0F);
            int x_row_index = x_start;
            int y_row_index = y_start;

            for (int row = 0; row < col; ++row) {
                float_complex a = ap[kk + row];
                y[y_row_index] += temp1 * a;
                temp2 += conjf(a) * x[x_row_index];
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += (temp1 * csetf(crealf(ap[kk + col]), 0.0F)) + (alpha * temp2);
            kk += col + 1;
        }
    } else {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            float_complex temp1 = alpha * x[x_col_index];
            float_complex temp2 = csetf(0.0F, 0.0F);
            int x_row_index = x_col_index + incx;
            int y_row_index = y_col_index + incy;

            y[y_col_index] += temp1 * csetf(crealf(ap[kk]), 0.0F);

            for (int row = col + 1; row < n; ++row) {
                float_complex a = ap[kk + (row - col)];
                y[y_row_index] += temp1 * a;
                temp2 += conjf(a) * x[x_row_index];
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += alpha * temp2;
            kk += n - col;
        }
    }
}
