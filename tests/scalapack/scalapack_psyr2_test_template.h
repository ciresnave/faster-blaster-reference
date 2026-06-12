#ifndef SCALAPACK_PSYR2_FN
#error SCALAPACK_PSYR2_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2_LABEL
#error SCALAPACK_PSYR2_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2_TYPE
#error SCALAPACK_PSYR2_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2_VALUE
#error SCALAPACK_PSYR2_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2_ASSERT_EQ
#error SCALAPACK_PSYR2_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void psyr2_assert_triangle_close(const SCALAPACK_PSYR2_TYPE *actual, const SCALAPACK_PSYR2_TYPE *expected,
                                       int n, int lda, char uplo, const char *label_prefix) {
    int lower = (uplo == 'L' || uplo == 'l');

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", label_prefix, row, column);
            SCALAPACK_PSYR2_ASSERT_EQ(actual[row + (column * lda)], expected[row + (column * lda)], label);
        }
    }
}

static void psyr2_apply_expected(char uplo, int n, SCALAPACK_PSYR2_TYPE alpha, const SCALAPACK_PSYR2_TYPE *x,
                                 int incx, const SCALAPACK_PSYR2_TYPE *y, int incy, SCALAPACK_PSYR2_TYPE *a,
                                 int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (column * lda)] += (alpha * x[x_start + (row * incx)] * y[y_start + (column * incy)]) +
                                        (alpha * y[y_start + (row * incy)] * x[x_start + (column * incx)]);
        }
    }
}

static void test_upper_update_is_symmetric_and_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYR2_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYR2_LABEL ": upper update is symmetric and ignores offsets");

    {
        char uplo = 'U';
        int n = 3;
        int ix = 17;
        int jx = 19;
        int iy = 23;
        int jy = 29;
        int ia = 31;
        int ja = 37;
        int incx = 1;
        int incy = 1;
        int descx[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int descy[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int desca[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        SCALAPACK_PSYR2_TYPE alpha = SCALAPACK_PSYR2_VALUE(0.75, -0.5);
        SCALAPACK_PSYR2_TYPE a[9] = {
            SCALAPACK_PSYR2_VALUE(1.0, 0.5),
            SCALAPACK_PSYR2_VALUE(50.0, 50.0),
            SCALAPACK_PSYR2_VALUE(51.0, 51.0),
            SCALAPACK_PSYR2_VALUE(2.0, -1.0),
            SCALAPACK_PSYR2_VALUE(3.0, 1.25),
            SCALAPACK_PSYR2_VALUE(52.0, 52.0),
            SCALAPACK_PSYR2_VALUE(-4.0, 2.0),
            SCALAPACK_PSYR2_VALUE(0.75, -0.5),
            SCALAPACK_PSYR2_VALUE(5.0, -2.0),
        };
        SCALAPACK_PSYR2_TYPE x[3] = {
            SCALAPACK_PSYR2_VALUE(1.0, 2.0),
            SCALAPACK_PSYR2_VALUE(-0.5, 3.0),
            SCALAPACK_PSYR2_VALUE(2.5, -1.0),
        };
        SCALAPACK_PSYR2_TYPE y[3] = {
            SCALAPACK_PSYR2_VALUE(-1.5, 0.5),
            SCALAPACK_PSYR2_VALUE(2.0, -0.25),
            SCALAPACK_PSYR2_VALUE(0.75, 1.5),
        };
        SCALAPACK_PSYR2_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        psyr2_apply_expected(uplo, n, alpha, x, incx, y, incy, expected, n);

        SCALAPACK_PSYR2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                           desca);

        psyr2_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR2_LABEL " upper offsets");
    }
}

static void test_lower_update_supports_negative_strides(void) {
    TEST_CASE(SCALAPACK_PSYR2_LABEL ": lower update supports negative strides");

    {
        char uplo = 'L';
        int n = 3;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int incx = -1;
        int incy = -1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR2_TYPE alpha = SCALAPACK_PSYR2_VALUE(-1.0, 0.5);
        SCALAPACK_PSYR2_TYPE a[9] = {
            SCALAPACK_PSYR2_VALUE(2.0, -1.0),
            SCALAPACK_PSYR2_VALUE(1.0, 3.0),
            SCALAPACK_PSYR2_VALUE(-2.0, 1.0),
            SCALAPACK_PSYR2_VALUE(60.0, 60.0),
            SCALAPACK_PSYR2_VALUE(4.0, 0.5),
            SCALAPACK_PSYR2_VALUE(0.25, -2.0),
            SCALAPACK_PSYR2_VALUE(61.0, 61.0),
            SCALAPACK_PSYR2_VALUE(62.0, 62.0),
            SCALAPACK_PSYR2_VALUE(6.0, 1.5),
        };
        SCALAPACK_PSYR2_TYPE x[3] = {
            SCALAPACK_PSYR2_VALUE(3.0, -1.0),
            SCALAPACK_PSYR2_VALUE(-2.0, 0.25),
            SCALAPACK_PSYR2_VALUE(1.0, 2.0),
        };
        SCALAPACK_PSYR2_TYPE y[3] = {
            SCALAPACK_PSYR2_VALUE(-0.5, 1.5),
            SCALAPACK_PSYR2_VALUE(2.25, -1.0),
            SCALAPACK_PSYR2_VALUE(0.75, 0.5),
        };
        SCALAPACK_PSYR2_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        psyr2_apply_expected(uplo, n, alpha, x, incx, y, incy, expected, n);

        SCALAPACK_PSYR2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                           desca);

        psyr2_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR2_LABEL " lower negative stride");
    }
}

static void test_zero_alpha_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYR2_LABEL ": zero alpha leaves stored triangle unchanged");

    {
        char uplo = 'U';
        int n = 2;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR2_TYPE alpha = SCALAPACK_PSYR2_VALUE(0.0, 0.0);
        SCALAPACK_PSYR2_TYPE a[4] = {
            SCALAPACK_PSYR2_VALUE(1.0, 2.0),
            SCALAPACK_PSYR2_VALUE(80.0, 80.0),
            SCALAPACK_PSYR2_VALUE(-3.0, 0.5),
            SCALAPACK_PSYR2_VALUE(4.0, -1.0),
        };
        SCALAPACK_PSYR2_TYPE x[2] = {
            SCALAPACK_PSYR2_VALUE(2.0, 1.0),
            SCALAPACK_PSYR2_VALUE(-1.0, 3.0),
        };
        SCALAPACK_PSYR2_TYPE y[2] = {
            SCALAPACK_PSYR2_VALUE(-0.5, 2.0),
            SCALAPACK_PSYR2_VALUE(1.5, -1.0),
        };
        SCALAPACK_PSYR2_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PSYR2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                           desca);

        psyr2_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR2_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYR2_LABEL ": n = 0 quick return leaves matrix unchanged");

    {
        char uplo = 'L';
        int n = 0;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int incx = 1;
        int incy = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR2_TYPE alpha = SCALAPACK_PSYR2_VALUE(1.0, 0.0);
        SCALAPACK_PSYR2_TYPE a[3] = {
            SCALAPACK_PSYR2_VALUE(5.0, -1.0),
            SCALAPACK_PSYR2_VALUE(-2.0, 3.0),
            SCALAPACK_PSYR2_VALUE(4.0, 6.0),
        };
        SCALAPACK_PSYR2_TYPE x[1] = {SCALAPACK_PSYR2_VALUE(7.0, 8.0)};
        SCALAPACK_PSYR2_TYPE y[1] = {SCALAPACK_PSYR2_VALUE(-9.0, 10.0)};
        SCALAPACK_PSYR2_TYPE expected[3];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PSYR2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                           desca);

        for (int index = 0; index < 3; ++index) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return A[%d]", SCALAPACK_PSYR2_LABEL, index);
            SCALAPACK_PSYR2_ASSERT_EQ(a[index], expected[index], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_upper_update_is_symmetric_and_ignores_offsets();
    test_lower_update_supports_negative_strides();
    test_zero_alpha_leaves_matrix_unchanged();
    test_zero_length_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PSYR2_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
