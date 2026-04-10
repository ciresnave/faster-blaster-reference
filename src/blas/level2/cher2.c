#include <blas_reference.h>

void cher2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx, const float_complex *y,
               int incy, float_complex *a, int lda) {
    float_complex alpha_conj;
    int x_start;
    int y_start;
    int x_i_index;
    int y_i_index;
    int upper;

    if (n <= 0 || incx == 0 || incy == 0) {
        return;
    }

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    alpha_conj = conjf(alpha);
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;
    x_i_index = x_start;
    y_i_index = y_start;
    upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        float_complex x_i = x[x_i_index];
        float_complex y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            float_complex update = (alpha * x_i * conjf(y[y_j_index])) + (alpha_conj * y_i * conjf(x[x_j_index]));

            if (i == j) {
                a[a_index] = csetf(crealf(a[a_index]) + crealf(update), 0.0F);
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
