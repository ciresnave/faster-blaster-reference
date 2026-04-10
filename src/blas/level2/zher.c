#include <blas_reference.h>

void zher_ref(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *a, int lda) {
    int x_start;
    int x_i_index;
    int upper;

    if (n <= 0 || incx == 0 || alpha == 0.0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    x_i_index = x_start;
    upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        double_complex x_i = x[x_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            double_complex update = alpha * x_i * conj(x[x_j_index]);

            if (i == j) {
                a[a_index] = cset(creal(a[a_index]) + creal(update), 0.0);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
        }

        x_i_index += incx;
    }
}
