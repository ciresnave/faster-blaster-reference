/**
 * @file zhpmv.c
 * @brief Reference implementation of ZHPMV (Complex double Hermitian packed MV)
 *
 * ZHPMV: y := alpha*A*x + beta*y where A is Hermitian packed
 */
#include <blas_reference.h>

void zhpmv_ref(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x, int incx,
               double_complex beta, double_complex *y, int incy) {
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

        if (creal(beta) == 0.0 && cimag(beta) == 0.0) {
            y[y_index] = cset(0.0, 0.0);
        } else if (creal(beta) != 1.0 || cimag(beta) != 0.0) {
            y[y_index] *= beta;
        }
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    kk = 0;
    if (upper) {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            double_complex temp1 = alpha * x[x_col_index];
            double_complex temp2 = cset(0.0, 0.0);
            int x_row_index = x_start;
            int y_row_index = y_start;

            for (int row = 0; row < col; ++row) {
                double_complex a = ap[kk + row];
                y[y_row_index] += temp1 * a;
                temp2 += conj(a) * x[x_row_index];
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += (temp1 * cset(creal(ap[kk + col]), 0.0)) + (alpha * temp2);
            kk += col + 1;
        }
    } else {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            double_complex temp1 = alpha * x[x_col_index];
            double_complex temp2 = cset(0.0, 0.0);
            int x_row_index = x_col_index + incx;
            int y_row_index = y_col_index + incy;

            y[y_col_index] += temp1 * cset(creal(ap[kk]), 0.0);

            for (int row = col + 1; row < n; ++row) {
                double_complex a = ap[kk + (row - col)];
                y[y_row_index] += temp1 * a;
                temp2 += conj(a) * x[x_row_index];
                x_row_index += incx;
                y_row_index += incy;
            }

            y[y_col_index] += alpha * temp2;
            kk += n - col;
        }
    }
}
