#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* Complex single precision Hermitian packed rank-2 update (C calling convention) */
__attribute__((noinline)) void chpr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                         const float_complex *y, int incy, float_complex *ap) {
    int upper;
    int x_start;
    int y_start;
    int kk;

    if (n <= 0)
        return;
    if (incx == 0 || incy == 0)
        return;
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f)
        return;

    upper = (uplo == 'U' || uplo == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;
    kk = 0;

    if (upper) {
        for (int col = 0; col < n; ++col) {
            int x_col_index = x_start + (col * incx);
            int y_col_index = y_start + (col * incy);
            float_complex x_col = x[x_col_index];
            float_complex y_col = y[y_col_index];
            int x_row_index = x_start;
            int y_row_index = y_start;

            for (int row = 0; row <= col; ++row) {
                float_complex update =
                    alpha * x[x_row_index] * conjf(y_col) + conjf(alpha) * y[y_row_index] * conjf(x_col);

                if (row == col) {
                    ap[kk + row] = csetf(crealf(ap[kk + row]) + crealf(update), 0.0f);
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
            float_complex x_col = x[x_col_index];
            float_complex y_col = y[y_col_index];
            int x_row_index = x_col_index;
            int y_row_index = y_col_index;

            for (int row = col; row < n; ++row) {
                float_complex update =
                    alpha * x[x_row_index] * conjf(y_col) + conjf(alpha) * y[y_row_index] * conjf(x_col);
                int offset = row - col;

                if (row == col) {
                    ap[kk + offset] = csetf(crealf(ap[kk + offset]) + crealf(update), 0.0f);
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
void chpr2_(const char *uplo, const int *n, const float_complex *alpha, const float_complex *x, const int *incx,
            const float_complex *y, const int *incy, float_complex *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !ap)
        return;
    chpr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, ap);
}

/* chpr2: no-underscore C alias for Fortran-convention chpr2_ */
void chpr2(const char *uplo, const int *n, const float_complex *alpha, const float_complex *x, const int *incx,
           const float_complex *y, const int *incy, float_complex *ap) {
    chpr2_(uplo, n, alpha, x, incx, y, incy, ap);
}
