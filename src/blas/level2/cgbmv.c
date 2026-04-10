#include <blas_reference.h>

void cgbmv_ref(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *a, int lda,
               const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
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
    if (crealf(beta) == 0.0F && cimagf(beta) == 0.0F) {
        for (int i = 0; i < len_y; ++i) {
            y[y_index] = csetf(0.0F, 0.0F);
            y_index += incy;
        }
    } else if (crealf(beta) != 1.0F || cimagf(beta) != 0.0F) {
        for (int i = 0; i < len_y; ++i) {
            y[y_index] *= beta;
            y_index += incy;
        }
    }

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            float_complex sum = csetf(0.0F, 0.0F);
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
            float_complex sum = csetf(0.0F, 0.0F);
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                int band_row = ku + row - col;

                if (band_row >= 0 && band_row < lda) {
                    float_complex a_value = a[band_row + (col * lda)];
                    if (conjugate) {
                        a_value = conjf(a_value);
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
