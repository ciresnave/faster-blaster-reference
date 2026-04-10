#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* Complex double precision Hermitian packed rank-2 update (C calling convention) */
__attribute__((noinline)) void zhpr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                         const double_complex *y, int incy, double_complex *ap) {
    int upper;
    int x_start;
    int y_start;
    int kk;

    if (n <= 0)
        return;
    if (incx == 0 || incy == 0)
        return;
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0)
        return;

    upper = (uplo == 'U' || uplo == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;
    kk = 0;

    if (upper) {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            double_complex x_col = x[x_col_index];
            double_complex y_col = y[y_col_index];
            int x_row_index = x_start;
            int y_row_index = y_start;

            for (int row = 0; row <= col; ++row) {
                double_complex update =
                    alpha * x[x_row_index] * conj(y_col) + conj(alpha) * y[y_row_index] * conj(x_col);

                if (row == col) {
                    ap[kk + row] = cset(creal(ap[kk + row]) + creal(update), 0.0);
                } else {
                    ap[kk + row] += update;
                }
                x_row_index += incx;
                y_row_index += incy;
            }

            kk += col + 1;
        }
    } else {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            double_complex x_col = x[x_col_index];
            double_complex y_col = y[y_col_index];
            int x_row_index = x_col_index;
            int y_row_index = y_col_index;

            for (int row = col; row < n; ++row) {
                double_complex update =
                    alpha * x[x_row_index] * conj(y_col) + conj(alpha) * y[y_row_index] * conj(x_col);
                int offset = row - col;

                if (row == col) {
                    ap[kk + offset] = cset(creal(ap[kk + offset]) + creal(update), 0.0);
                } else {
                    ap[kk + offset] += update;
                }
                x_row_index += incx;
                y_row_index += incy;
            }

            kk += n - col;
        }
    }
}

/* Fortran wrapper (pass-by-reference convention) */
void zhpr2_(const char *uplo, const int *n, const double_complex *alpha, const double_complex *x, const int *incx,
            const double_complex *y, const int *incy, double_complex *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !ap)
        return;
    zhpr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, ap);
}

/* zhpr2: no-underscore C alias for Fortran-convention zhpr2_ */
void zhpr2(const char *uplo, const int *n, const double_complex *alpha, const double_complex *x, const int *incx,
           const double_complex *y, const int *incy, double_complex *ap) {
    zhpr2_(uplo, n, alpha, x, incx, y, incy, ap);
}
