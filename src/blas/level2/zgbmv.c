#include <blas_reference.h>

void zgbmv_ref(char trans, int m, int n, int kl, int ku, double_complex alpha, const double_complex *a, int lda,
               const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int conjugate;
    int transpose;
    int len_x;
    int len_y;
    int x_start;
    int y_start;
    int y_index;

    if (m <= 0 || n <= 0 || incx == 0 || incy == 0) {
        return;
    }

    conjugate = (trans == 'C' || trans == 'c');
    transpose = (trans == 'T' || trans == 't' || conjugate);
    len_x = transpose ? m : n;
    len_y = transpose ? n : m;
    x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    y_start = (incy > 0) ? 0 : (1 - len_y) * incy;

    y_index = y_start;
    if (creal(beta) == 0.0 && cimag(beta) == 0.0) {
        for (int i = 0; i < len_y; ++i) {
            y[y_index] = cset(0.0, 0.0);
            y_index += incy;
        }
    } else if (creal(beta) != 1.0 || cimag(beta) != 0.0) {
        for (int i = 0; i < len_y; ++i) {
            y[y_index] *= beta;
            y_index += incy;
        }
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double_complex sum = cset(0.0, 0.0);
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                int band_row = ku + row - col;

                if (band_row >= 0 && band_row < lda) {
                    sum += a[band_row + (col * lda)] * x[x_index];
                }
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double_complex sum = cset(0.0, 0.0);
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                int band_row = ku + row - col;

                if (band_row >= 0 && band_row < lda) {
                    double_complex a_value = a[band_row + (col * lda)];
                    if (conjugate) {
                        a_value = conj(a_value);
                    }
                    sum += a_value * x[x_index];
                }
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}
