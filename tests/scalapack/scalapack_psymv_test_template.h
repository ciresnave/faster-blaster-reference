#ifndef SCALAPACK_PSYMV_FN
#error SCALAPACK_PSYMV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMV_LABEL
#error SCALAPACK_PSYMV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMV_TYPE
#error SCALAPACK_PSYMV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMV_VALUE
#error SCALAPACK_PSYMV_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMV_ZERO
#error SCALAPACK_PSYMV_ZERO must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMV_ASSERT_EQ
#error SCALAPACK_PSYMV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PSYMV_TYPE psymv_matrix_entry(const SCALAPACK_PSYMV_TYPE *a, int lda, char uplo, int row,
                                               int column) {
    int lower = (uplo == 'L' || uplo == 'l');

    if (lower) {
        return (row >= column) ? a[row + (column * lda)] : a[column + (row * lda)];
    }

    return (row <= column) ? a[row + (column * lda)] : a[column + (row * lda)];
}

static void psymv_assert_vector_close(const SCALAPACK_PSYMV_TYPE *actual, const SCALAPACK_PSYMV_TYPE *expected,
                                      int n, int incy, const char *label_prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int index = 0; index < n; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, index);
        SCALAPACK_PSYMV_ASSERT_EQ(actual[y_start + (index * incy)], expected[y_start + (index * incy)], label);
    }
}

static void psymv_apply_expected(char uplo, int n, SCALAPACK_PSYMV_TYPE alpha, const SCALAPACK_PSYMV_TYPE *a,
                                 int lda, const SCALAPACK_PSYMV_TYPE *x, int incx, SCALAPACK_PSYMV_TYPE beta,
                                 SCALAPACK_PSYMV_TYPE *y, int incy) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        SCALAPACK_PSYMV_TYPE sum = SCALAPACK_PSYMV_ZERO();
        int y_index = y_start + (row * incy);

        for (int column = 0; column < n; ++column) {
            sum += psymv_matrix_entry(a, lda, uplo, row, column) * x[x_start + (column * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_upper_path_uses_symmetric_mirroring_and_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYMV_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYMV_LABEL ": upper path mirrors symmetric entries and ignores offsets");

    {
        char uplo = 'U';
        int n = 3;
        int ia = 41;
        int ja = 43;
        int ix = 47;
        int jx = 53;
        int iy = 59;
        int jy = 61;
        int incx = 1;
        int incy = 1;
        int desca[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int descx[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        int descy[9] = {31, 32, 33, 34, 35, 36, 37, 38, 39};
        SCALAPACK_PSYMV_TYPE alpha = SCALAPACK_PSYMV_VALUE(1.5, -0.5);
        SCALAPACK_PSYMV_TYPE beta = SCALAPACK_PSYMV_VALUE(-0.25, 0.75);
        SCALAPACK_PSYMV_TYPE a[9] = {
            SCALAPACK_PSYMV_VALUE(2.0, 1.0),
            SCALAPACK_PSYMV_VALUE(10.0, 10.0),
            SCALAPACK_PSYMV_VALUE(11.0, 11.0),
            SCALAPACK_PSYMV_VALUE(1.0, 2.0),
            SCALAPACK_PSYMV_VALUE(3.0, -1.0),
            SCALAPACK_PSYMV_VALUE(12.0, 12.0),
            SCALAPACK_PSYMV_VALUE(-2.0, 1.5),
            SCALAPACK_PSYMV_VALUE(0.5, -0.25),
            SCALAPACK_PSYMV_VALUE(4.0, 2.0),
        };
        SCALAPACK_PSYMV_TYPE x[3] = {
            SCALAPACK_PSYMV_VALUE(1.0, -1.0),
            SCALAPACK_PSYMV_VALUE(2.0, 0.5),
            SCALAPACK_PSYMV_VALUE(-0.25, 3.0),
        };
        SCALAPACK_PSYMV_TYPE y[3] = {
            SCALAPACK_PSYMV_VALUE(1.0, 2.0),
            SCALAPACK_PSYMV_VALUE(-2.0, 1.0),
            SCALAPACK_PSYMV_VALUE(0.5, -1.5),
        };
        SCALAPACK_PSYMV_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        psymv_apply_expected(uplo, n, alpha, a, n, x, incx, beta, expected, incy);

        SCALAPACK_PSYMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        psymv_assert_vector_close(y, expected, n, incy, SCALAPACK_PSYMV_LABEL " upper offsets");
    }
}

static void test_lower_path_supports_negative_strides(void) {
    TEST_CASE(SCALAPACK_PSYMV_LABEL ": lower path supports negative strides");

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
        SCALAPACK_PSYMV_TYPE alpha = SCALAPACK_PSYMV_VALUE(-0.5, 1.25);
        SCALAPACK_PSYMV_TYPE beta = SCALAPACK_PSYMV_VALUE(0.5, -0.25);
        SCALAPACK_PSYMV_TYPE a[9] = {
            SCALAPACK_PSYMV_VALUE(2.0, 1.0),
            SCALAPACK_PSYMV_VALUE(1.0, -2.0),
            SCALAPACK_PSYMV_VALUE(-1.5, 0.75),
            SCALAPACK_PSYMV_VALUE(13.0, 13.0),
            SCALAPACK_PSYMV_VALUE(3.0, -1.0),
            SCALAPACK_PSYMV_VALUE(0.25, -1.0),
            SCALAPACK_PSYMV_VALUE(14.0, 14.0),
            SCALAPACK_PSYMV_VALUE(15.0, 15.0),
            SCALAPACK_PSYMV_VALUE(4.0, 2.0),
        };
        SCALAPACK_PSYMV_TYPE x[3] = {
            SCALAPACK_PSYMV_VALUE(3.0, -1.0),
            SCALAPACK_PSYMV_VALUE(-2.0, 0.5),
            SCALAPACK_PSYMV_VALUE(1.0, 2.0),
        };
        SCALAPACK_PSYMV_TYPE y[3] = {
            SCALAPACK_PSYMV_VALUE(1.0, -3.0),
            SCALAPACK_PSYMV_VALUE(2.0, 4.0),
            SCALAPACK_PSYMV_VALUE(-0.5, 1.5),
        };
        SCALAPACK_PSYMV_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        psymv_apply_expected(uplo, n, alpha, a, n, x, incx, beta, expected, incy);

        SCALAPACK_PSYMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        psymv_assert_vector_close(y, expected, n, incy, SCALAPACK_PSYMV_LABEL " lower negative stride");
    }
}

static void test_zero_alpha_scales_existing_y(void) {
    TEST_CASE(SCALAPACK_PSYMV_LABEL ": zero alpha scales existing y by beta only");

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
        SCALAPACK_PSYMV_TYPE alpha = SCALAPACK_PSYMV_VALUE(0.0, 0.0);
        SCALAPACK_PSYMV_TYPE beta = SCALAPACK_PSYMV_VALUE(0.5, -0.25);
        SCALAPACK_PSYMV_TYPE a[4] = {
            SCALAPACK_PSYMV_VALUE(1.0, 3.0),
            SCALAPACK_PSYMV_VALUE(99.0, 99.0),
            SCALAPACK_PSYMV_VALUE(2.0, -1.5),
            SCALAPACK_PSYMV_VALUE(-4.0, 0.25),
        };
        SCALAPACK_PSYMV_TYPE x[2] = {
            SCALAPACK_PSYMV_VALUE(7.0, -2.0),
            SCALAPACK_PSYMV_VALUE(-1.0, 4.0),
        };
        SCALAPACK_PSYMV_TYPE y[2] = {
            SCALAPACK_PSYMV_VALUE(2.0, -3.0),
            SCALAPACK_PSYMV_VALUE(-1.5, 0.5),
        };
        SCALAPACK_PSYMV_TYPE expected[2];

        memcpy(expected, y, sizeof(y));
        psymv_apply_expected(uplo, n, alpha, a, n, x, incx, beta, expected, incy);

        SCALAPACK_PSYMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        psymv_assert_vector_close(y, expected, n, incy, SCALAPACK_PSYMV_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_y_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYMV_LABEL ": n = 0 quick return leaves y unchanged");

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
        SCALAPACK_PSYMV_TYPE alpha = SCALAPACK_PSYMV_VALUE(1.0, 0.0);
        SCALAPACK_PSYMV_TYPE beta = SCALAPACK_PSYMV_VALUE(1.0, 0.0);
        SCALAPACK_PSYMV_TYPE a[1] = {SCALAPACK_PSYMV_VALUE(5.0, 6.0)};
        SCALAPACK_PSYMV_TYPE x[1] = {SCALAPACK_PSYMV_VALUE(7.0, 8.0)};
        SCALAPACK_PSYMV_TYPE y[2] = {
            SCALAPACK_PSYMV_VALUE(9.0, -1.0),
            SCALAPACK_PSYMV_VALUE(-2.0, 3.0),
        };
        SCALAPACK_PSYMV_TYPE expected[2];

        memcpy(expected, y, sizeof(y));

        SCALAPACK_PSYMV_FN(&uplo, &n, &alpha, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx, &beta, y, &iy, &jy,
                           descy, &incy);

        SCALAPACK_PSYMV_ASSERT_EQ(y[0], expected[0], SCALAPACK_PSYMV_LABEL " quick return y[0]");
        SCALAPACK_PSYMV_ASSERT_EQ(y[1], expected[1], SCALAPACK_PSYMV_LABEL " quick return y[1]");
    }
}

int main(void) {
    reset_test_stats();
    test_upper_path_uses_symmetric_mirroring_and_ignores_offsets();
    test_lower_path_supports_negative_strides();
    test_zero_alpha_scales_existing_y();
    test_zero_length_quick_return_leaves_y_unchanged();
    print_test_summary(SCALAPACK_PSYMV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
