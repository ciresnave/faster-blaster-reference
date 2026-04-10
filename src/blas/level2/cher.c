#include <blas_reference.h>

void cher_ref(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *a, int lda) {
    int x_start;
    int x_i_index;
    int upper;

    if (n <= 0 || incx == 0 || alpha == 0.0F) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    x_i_index = x_start;
    upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        float_complex x_i = x[x_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            float_complex update = alpha * x_i * conjf(x[x_j_index]);

            if (i == j) {
                a[a_index] = csetf(crealf(a[a_index]) + crealf(update), 0.0F);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
        }

        x_i_index += incx;
    }
}
