#include <blas_reference.h>

void zher2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx, const double_complex *y,
               int incy, double_complex *a, int lda) {
    double_complex alpha_conj;
    int x_start;
    int y_start;
    int x_i_index;
    int y_i_index;
    int upper;

    if (n <= 0 || incx == 0 || incy == 0) {
        return;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    alpha_conj = conj(alpha);
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;
    x_i_index = x_start;
    y_i_index = y_start;
    upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        double_complex x_i = x[x_i_index];
        double_complex y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            double_complex update = (alpha * x_i * conj(y[y_j_index])) + (alpha_conj * y_i * conj(x[x_j_index]));

            if (i == j) {
                a[a_index] = cset(creal(a[a_index]) + creal(update), 0.0);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
            y_j_index += incy;
        }

        x_i_index += incx;
        y_i_index += incy;
    }
}
