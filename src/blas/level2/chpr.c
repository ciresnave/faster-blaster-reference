#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* chpr - Hermitian packed rank-1 update (complex single) */
BLAS_L2_KERNEL
void chpr_(char *uplo, int *n, float *alpha, float_complex *x, int *incx, float_complex *ap) {
    int upper;
    int x_start;
    int kk;

    if (!uplo || !n || !alpha || !x || !incx || !ap)
        return;

    upper = (*uplo == 'U' || *uplo == 'u');
    if (*n <= 0 || *incx == 0 || *alpha == 0.0f)
        return;

    x_start = (*incx > 0) ? 0 : (1 - *n) * (*incx);

    if (upper) {
        kk = 0;
        for (int col = 0; col < *n; ++col) {
            int x_col_index = x_start + (col * (*incx));
            float_complex x_col = x[x_col_index];
            float_complex scale = (*alpha) * conjf(x_col);
            int x_row_index = x_start;

            for (int row = 0; row <= col; ++row) {
                float_complex update = x[x_row_index] * scale;

                if (row == col) {
                    ap[kk + row] = csetf(crealf(ap[kk + row]) + crealf(update), 0.0f);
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
            float_complex x_col = x[x_col_index];
            float_complex scale = (*alpha) * conjf(x_col);
            int x_row_index = x_col_index;

            for (int row = col; row < *n; ++row) {
                float_complex update = x[x_row_index] * scale;
                int offset = row - col;

                if (row == col) {
                    ap[kk + offset] = csetf(crealf(ap[kk + offset]) + crealf(update), 0.0f);
                } else {
                    ap[kk + offset] += update;
                }
                x_row_index += *incx;
            }

            kk += *n - col;
        }
    }
}

