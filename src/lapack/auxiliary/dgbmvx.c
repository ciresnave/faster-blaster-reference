/* dgbmvx - Extended band matrix-vector multiply (double precision) */
#include <blas_reference.h>

extern void xerbla_(char *srname, int *info);

FBR_EXPORT void dgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                        int *incx, double *beta, double *y, int *incy) {
    int info = 0;
    int mm;
    int nn;
    int kll;
    int kuu;
    int ldabb;
    int incxx;
    int incyy;
    int len_x;
    int len_y;
    int x_start;
    int y_start;
    int transpose;
    char tr;
    double alpha_value;
    double beta_value;

    if (!trans || !m || !n || !kl || !ku || !alpha || !ldab || !incx || !beta || !incy) {
        return;
    }

    tr = *trans;
    mm = *m;
    nn = *n;
    kll = *kl;
    kuu = *ku;
    ldabb = *ldab;
    incxx = *incx;
    incyy = *incy;
    alpha_value = *alpha;
    beta_value = *beta;

    transpose = (tr == 'T' || tr == 't' || tr == 'C' || tr == 'c');
    if (!(tr == 'N' || tr == 'n' || transpose)) {
        info = 1;
    } else if (mm < 0) {
        info = 2;
    } else if (nn < 0) {
        info = 3;
    } else if (kll < 0) {
        info = 4;
    } else if (kuu < 0) {
        info = 5;
    } else if (ldabb < kll + kuu + 1) {
        info = 8;
    } else if (incxx == 0) {
        info = 10;
    } else if (incyy == 0) {
        info = 13;
    }

    if (info != 0) {
        xerbla_("DGBMVX", &info);
        return;
    }

    len_x = transpose ? mm : nn;
    len_y = transpose ? nn : mm;
    if (len_x == 0 || len_y == 0 || ((alpha_value == 0.0) && (beta_value == 1.0))) {
        return;
    }
    if (!ab || !x || !y) {
        return;
    }

    x_start = (incxx > 0) ? 0 : (1 - len_x) * incxx;
    y_start = (incyy > 0) ? 0 : (1 - len_y) * incyy;

    if (beta_value == 0.0) {
        int y_index = y_start;
        for (int i = 0; i < len_y; ++i) {
            y[y_index] = 0.0;
            y_index += incyy;
        }
    } else if (beta_value != 1.0) {
        int y_index = y_start;
        for (int i = 0; i < len_y; ++i) {
            y[y_index] *= beta_value;
            y_index += incyy;
        }
    }

    if (alpha_value == 0.0) {
        return;
    }

    if (!transpose) {
        int y_index = y_start;
        for (int row = 0; row < mm; ++row) {
            double sum = 0.0;
            int col_begin = (row - kll > 0) ? (row - kll) : 0;
            int col_end = (row + kuu < nn) ? (row + kuu) : (nn - 1);
            int x_index = x_start + (col_begin * incxx);

            for (int col = col_begin; col <= col_end; ++col) {
                int band_row = kuu + row - col;
                sum += ab[band_row + (col * ldabb)] * x[x_index];
                x_index += incxx;
            }

            y[y_index] += alpha_value * sum;
            y_index += incyy;
        }
    } else {
        int y_index = y_start;
        for (int col = 0; col < nn; ++col) {
            double sum = 0.0;
            int row_begin = (col - kuu > 0) ? (col - kuu) : 0;
            int row_end = (col + kll < mm) ? (col + kll) : (mm - 1);
            int x_index = x_start + (row_begin * incxx);

            for (int row = row_begin; row <= row_end; ++row) {
                int band_row = kuu + row - col;
                sum += ab[band_row + (col * ldabb)] * x[x_index];
                x_index += incxx;
            }

            y[y_index] += alpha_value * sum;
            y_index += incyy;
        }
    }
}
