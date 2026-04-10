#include <blas_reference.h>
extern void xerbla_(char *srname, int *info);

FBR_EXPORT void cgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float _Complex *alpha, float _Complex *ab,
                        int *ldab, float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy) {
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
    int conjugate;
    char tr;
    float _Complex alpha_value;
    float _Complex beta_value;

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

    conjugate = (tr == 'C' || tr == 'c');
    transpose = (tr == 'T' || tr == 't' || conjugate);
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
        xerbla_("CGBMVX", &info);
        return;
    }

    len_x = transpose ? mm : nn;
    len_y = transpose ? nn : mm;
    if (len_x == 0 || len_y == 0 ||
        ((crealf(alpha_value) == 0.0F) && (cimagf(alpha_value) == 0.0F) && (crealf(beta_value) == 1.0F) &&
         (cimagf(beta_value) == 0.0F))) {
        return;
    }
    if (!ab || !x || !y) {
        return;
    }

    x_start = (incxx > 0) ? 0 : (1 - len_x) * incxx;
    y_start = (incyy > 0) ? 0 : (1 - len_y) * incyy;

    if ((crealf(beta_value) == 0.0F) && (cimagf(beta_value) == 0.0F)) {
        int y_index = y_start;
        for (int i = 0; i < len_y; ++i) {
            y[y_index] = (0.0F + (0.0F * _Complex_I));
            y_index += incyy;
        }
    } else if ((crealf(beta_value) != 1.0F) || (cimagf(beta_value) != 0.0F)) {
        int y_index = y_start;
        for (int i = 0; i < len_y; ++i) {
            y[y_index] *= beta_value;
            y_index += incyy;
        }
    }

    if ((crealf(alpha_value) == 0.0F) && (cimagf(alpha_value) == 0.0F)) {
        return;
    }

    if (!transpose) {
        int y_index = y_start;
        for (int row = 0; row < mm; ++row) {
            float _Complex sum = (0.0F + (0.0F * _Complex_I));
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
            float _Complex sum = (0.0F + (0.0F * _Complex_I));
            int row_begin = (col - kuu > 0) ? (col - kuu) : 0;
            int row_end = (col + kll < mm) ? (col + kll) : (mm - 1);
            int x_index = x_start + (row_begin * incxx);

            for (int row = row_begin; row <= row_end; ++row) {
                int band_row = kuu + row - col;
                float _Complex a_value = ab[band_row + (col * ldabb)];
                if (conjugate) {
                    a_value = conjf(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incxx;
            }

            y[y_index] += alpha_value * sum;
            y_index += incyy;
        }
    }
}
