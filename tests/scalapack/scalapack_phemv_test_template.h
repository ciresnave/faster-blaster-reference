#ifndef SCALAPACK_PHEMV_FN
#error SCALAPACK_PHEMV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_LABEL
#error SCALAPACK_PHEMV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_TYPE
#error SCALAPACK_PHEMV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_VALUE
#error SCALAPACK_PHEMV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_REAL
#error SCALAPACK_PHEMV_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_CONJ
#error SCALAPACK_PHEMV_CONJ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMV_ASSERT_EQ
#error SCALAPACK_PHEMV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PHEMV_TYPE phemv_matrix_entry(const SCALAPACK_PHEMV_TYPE *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return SCALAPACK_PHEMV_VALUE(SCALAPACK_PHEMV_REAL(a[row + (col * lda)]), 0.0);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : SCALAPACK_PHEMV_CONJ(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : SCALAPACK_PHEMV_CONJ(a[col + (row * lda)]);
}

static void phemv_assert_vector_close(const SCALAPACK_PHEMV_TYPE *actual, const SCALAPACK_PHEMV_TYPE *expected, int n,
                                      int incy, const char *label_prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int index = 0; index < n; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, index);
        SCALAPACK_PHEMV_ASSERT_EQ(actual[y_start + (index * incy)], expected[y_start + (index * incy)], label);
    }
}

static void phemv_apply_expected(char uplo, int n, SCALAPACK_PHEMV_TYPE alpha, const SCALAPACK_PHEMV_TYPE *a,
                                 int lda, const SCALAPACK_PHEMV_TYPE *x, int incx, SCALAPACK_PHEMV_TYPE beta,
                                 SCALAPACK_PHEMV_TYPE *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        SCALAPACK_PHEMV_TYPE sum = SCALAPACK_PHEMV_VALUE(0.0, 0.0);
        int y_index = y_start + (row * incy);

        for (int column = 0; column < n; ++column) {
            sum += phemv_matrix_entry(a, lda, upper, row, column) * x[x_start + (column * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_upper_ignores_imaginary_diagonal_and_offsets(void) {
    TEST_SUITE(SCALAPACK_PHEMV_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEMV_LABEL ": upper ignores imaginary diagonal and offsets");

    {
        char uplo = 'U';
        int n = 3;
        int ia = 17;
        int ja = 19;
        int ix = 23;
        int jx = 29;
        int iy = 31;
        int jy = 37;
        int incx = 1;
        int incy = 1;
        int desca[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int descx[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int descy[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        SCALAPACK_PHEMV_TYPE alpha = SCALAPACK_PHEMV_VALUE(1.5, -0.5);
        SCALAPACK_PHEMV_TYPE beta = SCALAPACK_PHEMV_VALUE(-0.25, 0.75);
        SCALAPACK_PHEMV_TYPE a[9] = {
            SCALAPACK_PHEMV_VALUE(3.0, 9.0),
            SCALAPACK_PHEMV_VALUE(10.0, 10.0),
            SCALAPACK_PHEMV_VALUE(-4.0, -3.0),
            SCALAPACK_PHEMV_VALUE(1.0, 2.0),
            SCALAPACK_PHEMV_VALUE(4.0, -8.0),
            SCALAPACK_PHEMV_VALUE(11.0, 11.0),
            SCALAPACK_PHEMV_VALUE(-2.0, 1.5),
            SCALAPACK_PHEMV_VALUE(0.5, -0.25),
            SCALAPACK_PHEMV_VALUE(5.0, 7.0),
        };
        SCALAPACK_PHEMV_TYPE x[3] = {
            SCALAPACK_PHEMV_VALUE(1.0, -1.0),
            SCALAPACK_PHEMV_VALUE(2.0, 0.5),
            SCALAPACK_PHEMV_VALUE(-0.25, 3.0),
        };
        SCALAPACK_PHEMV_TYPE y[3] = {
            SCALAPACK_PHEMV_VALUE(1.0, 2.0),
            SCALAPACK_PHEMV_VALUE(-2.0, 1.0),
            SCALAPACK_PHEMV_VALUE(0.5, -1.5),
        };
        SCALAPACK_PHEMV_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        phemv_apply_expected(uplo, n, alpha, a, n, x, incx, beta, expected, incy);

        SCALAPACK_PHEMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        phemv_assert_vector_close(y, expected, n, incy, SCALAPACK_PHEMV_LABEL " upper");
    }
}

static void test_lower_supports_negative_strides(void) {
    TEST_CASE(SCALAPACK_PHEMV_LABEL ": lower supports negative strides");

    {
        char uplo = 'L';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = -1;
        int incy = -1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PHEMV_TYPE alpha = SCALAPACK_PHEMV_VALUE(-0.5, 1.25);
        SCALAPACK_PHEMV_TYPE beta = SCALAPACK_PHEMV_VALUE(0.5, -0.25);
        SCALAPACK_PHEMV_TYPE a[9] = {
            SCALAPACK_PHEMV_VALUE(2.0, 4.0),
            SCALAPACK_PHEMV_VALUE(1.0, -2.0),
            SCALAPACK_PHEMV_VALUE(-1.5, 0.75),
            SCALAPACK_PHEMV_VALUE(12.0, 12.0),
            SCALAPACK_PHEMV_VALUE(3.0, 5.0),
            SCALAPACK_PHEMV_VALUE(0.25, -1.0),
            SCALAPACK_PHEMV_VALUE(13.0, 13.0),
            SCALAPACK_PHEMV_VALUE(14.0, 14.0),
            SCALAPACK_PHEMV_VALUE(6.0, 8.0),
        };
        SCALAPACK_PHEMV_TYPE x[3] = {
            SCALAPACK_PHEMV_VALUE(3.0, -1.0),
            SCALAPACK_PHEMV_VALUE(-2.0, 0.5),
            SCALAPACK_PHEMV_VALUE(1.0, 2.0),
        };
        SCALAPACK_PHEMV_TYPE y[3] = {
            SCALAPACK_PHEMV_VALUE(1.0, -3.0),
            SCALAPACK_PHEMV_VALUE(2.0, 4.0),
            SCALAPACK_PHEMV_VALUE(-0.5, 1.5),
        };
        SCALAPACK_PHEMV_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        phemv_apply_expected(uplo, n, alpha, a, n, x, incx, beta, expected, incy);

        SCALAPACK_PHEMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        phemv_assert_vector_close(y, expected, n, incy, SCALAPACK_PHEMV_LABEL " lower neg stride");
    }
}

static void test_zero_alpha_scales_existing_y(void) {
    TEST_CASE(SCALAPACK_PHEMV_LABEL ": zero alpha reduces to beta scaling of y");

    {
        char uplo = 'U';
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PHEMV_TYPE alpha = SCALAPACK_PHEMV_VALUE(0.0, 0.0);
        SCALAPACK_PHEMV_TYPE beta = SCALAPACK_PHEMV_VALUE(-1.0, 0.5);
        SCALAPACK_PHEMV_TYPE a[4] = {
            SCALAPACK_PHEMV_VALUE(2.0, 3.0),
            SCALAPACK_PHEMV_VALUE(0.0, 0.0),
            SCALAPACK_PHEMV_VALUE(1.0, -2.0),
            SCALAPACK_PHEMV_VALUE(4.0, -5.0),
        };
        SCALAPACK_PHEMV_TYPE x[2] = {
            SCALAPACK_PHEMV_VALUE(1.0, 0.0),
            SCALAPACK_PHEMV_VALUE(0.0, 1.0),
        };
        SCALAPACK_PHEMV_TYPE y[2] = {
            SCALAPACK_PHEMV_VALUE(1.0, 2.0),
            SCALAPACK_PHEMV_VALUE(-3.0, 0.5),
        };
        SCALAPACK_PHEMV_TYPE expected[2];

        for (int index = 0; index < 2; ++index) {
            expected[index] = beta * y[index];
        }

        SCALAPACK_PHEMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        phemv_assert_vector_close(y, expected, n, incy, SCALAPACK_PHEMV_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_y_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEMV_LABEL ": n = 0 quick return leaves y unchanged");

    {
        char uplo = 'L';
        int n = 0;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int incx = 1;
        int incy = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        int descy[9] = {0};
        SCALAPACK_PHEMV_TYPE alpha = SCALAPACK_PHEMV_VALUE(1.0, 0.0);
        SCALAPACK_PHEMV_TYPE beta = SCALAPACK_PHEMV_VALUE(0.5, 0.0);
        SCALAPACK_PHEMV_TYPE a[4] = {
            SCALAPACK_PHEMV_VALUE(1.0, 2.0),
            SCALAPACK_PHEMV_VALUE(3.0, 4.0),
            SCALAPACK_PHEMV_VALUE(5.0, 6.0),
            SCALAPACK_PHEMV_VALUE(7.0, 8.0),
        };
        SCALAPACK_PHEMV_TYPE x[2] = {
            SCALAPACK_PHEMV_VALUE(-1.0, -2.0),
            SCALAPACK_PHEMV_VALUE(-3.0, -4.0),
        };
        SCALAPACK_PHEMV_TYPE y[3] = {
            SCALAPACK_PHEMV_VALUE(9.0, -1.0),
            SCALAPACK_PHEMV_VALUE(-2.0, 3.0),
            SCALAPACK_PHEMV_VALUE(4.0, -5.0),
        };
        SCALAPACK_PHEMV_TYPE expected[3];

        memcpy(expected, y, sizeof(y));

        SCALAPACK_PHEMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        for (int index = 0; index < 3; ++index) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return y[%d]", SCALAPACK_PHEMV_LABEL, index);
            SCALAPACK_PHEMV_ASSERT_EQ(y[index], expected[index], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_upper_ignores_imaginary_diagonal_and_offsets();
    test_lower_supports_negative_strides();
    test_zero_alpha_scales_existing_y();
    test_zero_length_quick_return_leaves_y_unchanged();
    print_test_summary(SCALAPACK_PHEMV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
