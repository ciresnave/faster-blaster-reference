#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* zhpr - Hermitian packed rank-1 update (complex double) */
BLAS_L2_KERNEL
void zhpr_(char *uplo, int *n, double *alpha, double_complex *x, int *incx, double_complex *ap) {
    int upper;
    int x_start;
    int kk;

    if (!uplo || !n || !alpha || !x || !incx || !ap)
        return;

    upper = (*uplo == 'U' || *uplo == 'u');
    if (*n <= 0 || *incx == 0 || *alpha == 0.0)
        return;

    x_start = (*incx > 0) ? 0 : (1 - *n) * (*incx);

    if (upper) {
        kk = 0;
        for (int col = 0; col < *n; ++col) {
            int x_col_index = x_start + (col * (*incx));
            double_complex x_col = x[x_col_index];
            double_complex scale = (*alpha) * conj(x_col);
            int x_row_index = x_start;

            for (int row = 0; row <= col; ++row) {
                double_complex update = x[x_row_index] * scale;

                if (row == col) {
                    ap[kk + row] = cset(creal(ap[kk + row]) + creal(update), 0.0);
                } else {
                    ap[kk + row] += update;
                }
                x_row_index += *incx;
            }

            kk += col + 1;
        }
    } else {
        kk = 0;
        for (int col = 0; col < *n; ++col) {
            int x_col_index = x_start + (col * (*incx));
            double_complex x_col = x[x_col_index];
            double_complex scale = (*alpha) * conj(x_col);
            int x_row_index = x_col_index;

            for (int row = col; row < *n; ++row) {
                double_complex update = x[x_row_index] * scale;
                int offset = row - col;

                if (row == col) {
                    ap[kk + offset] = cset(creal(ap[kk + offset]) + creal(update), 0.0);
                } else {
                    ap[kk + offset] += update;
                }
                x_row_index += *incx;
            }

            kk += *n - col;
        }
    }
}

