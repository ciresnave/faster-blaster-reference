#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

/* ztpmv2 - Triangular packed matrix-vector multiply (double_complex) */
LAPACK_AUX
void ztpmv2_(const char *uplo, const char *trans, const char *diag, const int *n, const double *ap, double *x,
             const int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx) {
        return;
    }
    int nn = *n;
    int ix = *incx;
    int upper = (*uplo == 'U' || *uplo == 'u');
    int unit = (*diag == 'U' || *diag == 'u');
    int notrans = (*trans == 'N' || *trans == 'n');
    int conj = (*trans == 'C' || *trans == 'c');
    if (notrans || conj) {
        if (upper) {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                double temp_re = 0.0;
                double temp_im = 0.0;
                for (int i = 0; i <= j; i++) {
                    int idx_x = 2 * (i * ix);
                    int idx_ap = 2 * k;
                    double a_re = ap[idx_ap];
                    double a_im = ap[idx_ap + 1];
                    if (conj) {
                        a_im = -a_im;
                    }
                    if (i == j && unit) {
                        a_re = 1.0;
                        a_im = 0.0;
                    }
                    double x_re = x[idx_x];
                    double x_im = x[idx_x + 1];
                    temp_re += a_re * x_re - a_im * x_im;
                    temp_im += a_re * x_im + a_im * x_re;
                    k++;
                }
                int idx_xj = 2 * (j * ix);
                x[idx_xj] = temp_re;
                x[idx_xj + 1] = temp_im;
            }
        } else {
            int k = 0;
            for (int j = 0; j < nn; j++) {
                double temp_re = 0.0;
                double temp_im = 0.0;
                for (int i = j; i < nn; i++) {
                    int idx_x = 2 * (i * ix);
                    int idx_ap = 2 * k;
                    double a_re = ap[idx_ap];
                    double a_im = ap[idx_ap + 1];
                    if (conj) {
                        a_im = -a_im;
                    }
                    if (i == j && unit) {
                        a_re = 1.0;
                        a_im = 0.0;
                    }
                    double x_re = x[idx_x];
                    double x_im = x[idx_x + 1];
                    temp_re += a_re * x_re - a_im * x_im;
                    temp_im += a_re * x_im + a_im * x_re;
                    k++;
                }
                int idx_xj = 2 * (j * ix);
                x[idx_xj] = temp_re;
                x[idx_xj + 1] = temp_im;
            }
        }
    }
}
