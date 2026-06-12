#ifndef SCALAPACK_PSYR_FN
#error SCALAPACK_PSYR_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR_LABEL
#error SCALAPACK_PSYR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR_TYPE
#error SCALAPACK_PSYR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR_VALUE
#error SCALAPACK_PSYR_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR_ASSERT_EQ
#error SCALAPACK_PSYR_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void psyr_assert_triangle_close(const SCALAPACK_PSYR_TYPE *actual, const SCALAPACK_PSYR_TYPE *expected, int n,
                                      int lda, char uplo, const char *label_prefix) {
    int lower = (uplo == 'L' || uplo == 'l');

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", label_prefix, row, column);
            SCALAPACK_PSYR_ASSERT_EQ(actual[row + (column * lda)], expected[row + (column * lda)], label);
        }
    }
}

static void psyr_apply_expected(char uplo, int n, SCALAPACK_PSYR_TYPE alpha, const SCALAPACK_PSYR_TYPE *x, int incx,
                                SCALAPACK_PSYR_TYPE *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (column * lda)] += alpha * x[x_start + (row * incx)] * x[x_start + (column * incx)];
        }
    }
}

static void test_upper_update_is_symmetric_and_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYR_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYR_LABEL ": upper update is symmetric and ignores offsets");

    {
        char uplo = 'U';
        int n = 3;
        int ix = 17;
        int jx = 19;
        int ia = 23;
        int ja = 29;
        int incx = 1;
        int descx[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int desca[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        SCALAPACK_PSYR_TYPE alpha = SCALAPACK_PSYR_VALUE(0.75, -0.5);
        SCALAPACK_PSYR_TYPE a[9] = {
            SCALAPACK_PSYR_VALUE(1.0, 0.5),
            SCALAPACK_PSYR_VALUE(50.0, 50.0),
            SCALAPACK_PSYR_VALUE(51.0, 51.0),
            SCALAPACK_PSYR_VALUE(2.0, -1.0),
            SCALAPACK_PSYR_VALUE(3.0, 1.25),
            SCALAPACK_PSYR_VALUE(52.0, 52.0),
            SCALAPACK_PSYR_VALUE(-4.0, 2.0),
            SCALAPACK_PSYR_VALUE(0.75, -0.5),
            SCALAPACK_PSYR_VALUE(5.0, -2.0),
        };
        SCALAPACK_PSYR_TYPE x[3] = {
            SCALAPACK_PSYR_VALUE(1.0, 2.0),
            SCALAPACK_PSYR_VALUE(-0.5, 3.0),
            SCALAPACK_PSYR_VALUE(2.5, -1.0),
        };
        SCALAPACK_PSYR_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        psyr_apply_expected(uplo, n, alpha, x, incx, expected, n);

        SCALAPACK_PSYR_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        psyr_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR_LABEL " upper offsets");
    }
}

static void test_lower_update_supports_negative_stride(void) {
    TEST_CASE(SCALAPACK_PSYR_LABEL ": lower update supports negative stride");

    {
        char uplo = 'L';
        int n = 3;
        int ix = 1;
        int jx = 1;
        int ia = 1;
        int ja = 1;
        int incx = -1;
        int descx[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR_TYPE alpha = SCALAPACK_PSYR_VALUE(-1.0, 0.5);
        SCALAPACK_PSYR_TYPE a[9] = {
            SCALAPACK_PSYR_VALUE(2.0, -1.0),
            SCALAPACK_PSYR_VALUE(1.0, 3.0),
            SCALAPACK_PSYR_VALUE(-2.0, 1.0),
            SCALAPACK_PSYR_VALUE(60.0, 60.0),
            SCALAPACK_PSYR_VALUE(4.0, 0.5),
            SCALAPACK_PSYR_VALUE(0.25, -2.0),
            SCALAPACK_PSYR_VALUE(61.0, 61.0),
            SCALAPACK_PSYR_VALUE(62.0, 62.0),
            SCALAPACK_PSYR_VALUE(6.0, 1.5),
        };
        SCALAPACK_PSYR_TYPE x[3] = {
            SCALAPACK_PSYR_VALUE(3.0, -1.0),
            SCALAPACK_PSYR_VALUE(-2.0, 0.25),
            SCALAPACK_PSYR_VALUE(1.0, 2.0),
        };
        SCALAPACK_PSYR_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        psyr_apply_expected(uplo, n, alpha, x, incx, expected, n);

        SCALAPACK_PSYR_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        psyr_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR_LABEL " lower negative stride");
    }
}

static void test_zero_alpha_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYR_LABEL ": zero alpha leaves stored triangle unchanged");

    {
        char uplo = 'U';
        int n = 2;
        int ix = 1;
        int jx = 1;
        int ia = 1;
        int ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR_TYPE alpha = SCALAPACK_PSYR_VALUE(0.0, 0.0);
        SCALAPACK_PSYR_TYPE a[4] = {
            SCALAPACK_PSYR_VALUE(1.0, 2.0),
            SCALAPACK_PSYR_VALUE(80.0, 80.0),
            SCALAPACK_PSYR_VALUE(-3.0, 0.5),
            SCALAPACK_PSYR_VALUE(4.0, -1.0),
        };
        SCALAPACK_PSYR_TYPE x[2] = {
            SCALAPACK_PSYR_VALUE(2.0, 1.0),
            SCALAPACK_PSYR_VALUE(-1.0, 3.0),
        };
        SCALAPACK_PSYR_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PSYR_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        psyr_assert_triangle_close(a, expected, n, n, uplo, SCALAPACK_PSYR_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYR_LABEL ": n = 0 quick return leaves matrix unchanged");

    {
        char uplo = 'L';
        int n = 0;
        int ix = 1;
        int jx = 1;
        int ia = 1;
        int ja = 1;
        int incx = 1;
        int descx[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PSYR_TYPE alpha = SCALAPACK_PSYR_VALUE(1.0, 0.0);
        SCALAPACK_PSYR_TYPE a[3] = {
            SCALAPACK_PSYR_VALUE(5.0, -1.0),
            SCALAPACK_PSYR_VALUE(-2.0, 3.0),
            SCALAPACK_PSYR_VALUE(4.0, 6.0),
        };
        SCALAPACK_PSYR_TYPE x[1] = {SCALAPACK_PSYR_VALUE(7.0, 8.0)};
        SCALAPACK_PSYR_TYPE expected[3];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PSYR_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        for (int index = 0; index < 3; ++index) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return A[%d]", SCALAPACK_PSYR_LABEL, index);
            SCALAPACK_PSYR_ASSERT_EQ(a[index], expected[index], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_upper_update_is_symmetric_and_ignores_offsets();
    test_lower_update_supports_negative_stride();
    test_zero_alpha_leaves_matrix_unchanged();
    test_zero_length_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PSYR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
