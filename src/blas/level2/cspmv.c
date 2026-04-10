/**
#include "blas_complex.h"
 * @file cspmv.c
 * @brief Reference implementation of CSPMV (Complex single Symmetric packed MV)
 *
 * CSPMV: y := alpha*A*x + beta*y where A is symmetric packed
 */
#include <blas_reference.h>

static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline float_complex cadd_f(float_complex a, float_complex b) { return (float_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)}; }

static int packed_index_f(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }

    return (col * n) - ((col * (col - 1)) / 2) + (row - col);
}

static float_complex symmetric_packed_entry_f(const float_complex *ap, int upper, int n, int row, int col) {
    int low = (row < col) ? row : col;
    int high = (row > col) ? row : col;

    if (upper) {
        return ap[packed_index_f(1, n, low, high)];
    }

    return ap[(low * n) - ((low * (low - 1)) / 2) + (high - low)];
}

void cspmv_ref(char uplo, int n, float_complex alpha, const float_complex *ap, const float_complex *x, int incx,
               float_complex beta, float_complex *y, int incy) {
    int upper;
    int x_start;
    int y_start;

    if (n <= 0 || incx == 0 || incy == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (__real__(beta) == 0.0F && __imag__(beta) == 0.0F) {
        for (int i = 0; i < n; i++) {
            int y_index = y_start + (i * incy);
            __real__(y[y_index]) = 0.0F;
            __imag__(y[y_index]) = 0.0F;
        }
    } else if (__real__(beta) != 1.0F || __imag__(beta) != 0.0F) {
        for (int i = 0; i < n; i++) {
            int y_index = y_start + (i * incy);
            y[y_index] = cmul_f(beta, y[y_index]);
        }
    }

    if (__real__(alpha) == 0.0F && __imag__(alpha) == 0.0F) {
        return;
    }

    for (int row = 0; row < n; ++row) {
        float_complex sum;
        int y_index = y_start + (row * incy);

        __real__(sum) = 0.0F;
        __imag__(sum) = 0.0F;

        for (int col = 0; col < n; ++col) {
            int x_index = x_start + (col * incx);
            float_complex a = symmetric_packed_entry_f(ap, upper, n, row, col);

            sum = cadd_f(sum, cmul_f(a, x[x_index]));
        }

        y[y_index] = cadd_f(y[y_index], cmul_f(alpha, sum));
    }
}
