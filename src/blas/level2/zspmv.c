/**
#include "blas_complex.h"
 * @file zspmv.c
 * @brief Reference implementation of ZSPMV (Complex double Symmetric packed MV)
 *
 * ZSPMV: y := alpha*A*x + beta*y where A is symmetric packed
 */
#include <blas_reference.h>

static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline double_complex cadd_d(double_complex a, double_complex b) { return (double_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)}; }

static int packed_index_d(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }

    return (col * n) - ((col * (col - 1)) / 2) + (row - col);
}

static double_complex symmetric_packed_entry_d(const double_complex *ap, int upper, int n, int row, int col) {
    int low = (row < col) ? row : col;
    int high = (row > col) ? row : col;

    if (upper) {
        return ap[packed_index_d(1, n, low, high)];
    }

    return ap[(low * n) - ((low * (low - 1)) / 2) + (high - low)];
}

void zspmv_ref(char uplo, int n, double_complex alpha, const double_complex *ap, const double_complex *x, int incx,
               double_complex beta, double_complex *y, int incy) {
    int upper;
    int x_start;
    int y_start;

    if (n <= 0 || incx == 0 || incy == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (__real__(beta) == 0.0 && __imag__(beta) == 0.0) {
        for (int i = 0; i < n; i++) {
            int y_index = y_start + (i * incy);
            __real__(y[y_index]) = 0.0;
            __imag__(y[y_index]) = 0.0;
        }
    } else if (__real__(beta) != 1.0 || __imag__(beta) != 0.0) {
        for (int i = 0; i < n; i++) {
            int y_index = y_start + (i * incy);
            y[y_index] = cmul_d(beta, y[y_index]);
        }
    }

    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) {
        return;
    }

    for (int row = 0; row < n; ++row) {
        double_complex sum;
        int y_index = y_start + (row * incy);

        __real__(sum) = 0.0;
        __imag__(sum) = 0.0;

        for (int col = 0; col < n; ++col) {
            int x_index = x_start + (col * incx);
            double_complex a = symmetric_packed_entry_d(ap, upper, n, row, col);

            sum = cadd_d(sum, cmul_d(a, x[x_index]));
        }

        y[y_index] = cadd_d(y[y_index], cmul_d(alpha, sum));
    }
}
