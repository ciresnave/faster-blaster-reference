#ifndef SCALAPACK_PGER_FN
#error SCALAPACK_PGER_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PGER_LABEL
#error SCALAPACK_PGER_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGER_TYPE
#error SCALAPACK_PGER_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGER_ASSERT_EQ
#error SCALAPACK_PGER_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pger_assert_matrix_close(const SCALAPACK_PGER_TYPE *actual, const SCALAPACK_PGER_TYPE *expected, int m,
                                     int n, int lda, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, row, column);
            SCALAPACK_PGER_ASSERT_EQ(actual[row + (column * lda)], expected[row + (column * lda)], label);
        }
    }
}

static void pger_apply_expected(int m, int n, SCALAPACK_PGER_TYPE alpha, const SCALAPACK_PGER_TYPE *x, int incx,
                                const SCALAPACK_PGER_TYPE *y, int incy, SCALAPACK_PGER_TYPE *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int column = 0; column < n; ++column) {
        int x_index = x_start;
        SCALAPACK_PGER_TYPE scaled_y = alpha * y[y_index];

        for (int row = 0; row < m; ++row) {
            a[row + (column * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void test_offsets_and_descriptors_are_ignored(void) {
    TEST_SUITE(SCALAPACK_PGER_LABEL " basic");
    TEST_CASE(SCALAPACK_PGER_LABEL ": offsets and descriptors are ignored");

    {
        int m = 2;
        int n = 3;
        int incx = 1;
        int incy = 1;
        int ix = 17;
        int jx = 19;
        int iy = 23;
        int jy = 29;
        int ia = 31;
        int ja = 37;
        int descx[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descy[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        SCALAPACK_PGER_TYPE alpha = SCALAPACK_PVALUE(1.0, -0.5);
        SCALAPACK_PGER_TYPE x[2] = {
            SCALAPACK_PVALUE(1.0, 2.0),
            SCALAPACK_PVALUE(-2.0, 0.5),
        };
        SCALAPACK_PGER_TYPE y[3] = {
            SCALAPACK_PVALUE(0.5, -1.0),
            SCALAPACK_PVALUE(3.0, 0.25),
            SCALAPACK_PVALUE(-1.5, 2.0),
        };
        SCALAPACK_PGER_TYPE a[6] = {
            SCALAPACK_PVALUE(1.0, 0.5),
            SCALAPACK_PVALUE(2.0, -1.0),
            SCALAPACK_PVALUE(-3.0, 1.5),
            SCALAPACK_PVALUE(0.0, 2.0),
            SCALAPACK_PVALUE(4.0, -0.5),
            SCALAPACK_PVALUE(-2.0, 3.0),
        };
        SCALAPACK_PGER_TYPE expected[6];

        memcpy(expected, a, sizeof(a));
        pger_apply_expected(m, n, alpha, x, incx, y, incy, expected, m);

        SCALAPACK_PGER_FN(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                          desca);

        pger_assert_matrix_close(a, expected, m, n, m, SCALAPACK_PGER_LABEL " ignored offsets");
    }
}

static void test_negative_strides_update_correct_elements(void) {
    TEST_CASE(SCALAPACK_PGER_LABEL ": negative strides update correct elements");

    {
        int m = 3;
        int n = 2;
        int incx = -1;
        int incy = -1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PGER_TYPE alpha = SCALAPACK_PVALUE(-0.75, 1.25);
        SCALAPACK_PGER_TYPE x[3] = {
            SCALAPACK_PVALUE(2.0, -1.0),
            SCALAPACK_PVALUE(-0.5, 0.25),
            SCALAPACK_PVALUE(1.5, 2.0),
        };
        SCALAPACK_PGER_TYPE y[2] = {
            SCALAPACK_PVALUE(3.0, 0.5),
            SCALAPACK_PVALUE(-1.0, -2.0),
        };
        SCALAPACK_PGER_TYPE a[6] = {
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 1.0),
            SCALAPACK_PVALUE(2.0, 2.0),
            SCALAPACK_PVALUE(3.0, 3.0),
            SCALAPACK_PVALUE(4.0, 4.0),
            SCALAPACK_PVALUE(5.0, 5.0),
        };
        SCALAPACK_PGER_TYPE expected[6];

        memcpy(expected, a, sizeof(a));
        pger_apply_expected(m, n, alpha, x, incx, y, incy, expected, m);

        SCALAPACK_PGER_FN(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                          desca);

        pger_assert_matrix_close(a, expected, m, n, m, SCALAPACK_PGER_LABEL " negative strides");
    }
}

static void test_zero_alpha_is_noop(void) {
    TEST_CASE(SCALAPACK_PGER_LABEL ": zero alpha leaves matrix unchanged");

    {
        int m = 2;
        int n = 2;
        int incx = 1;
        int incy = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PGER_TYPE alpha = SCALAPACK_PVALUE(0.0, 0.0);
        SCALAPACK_PGER_TYPE x[2] = {
            SCALAPACK_PVALUE(1.0, 1.0),
            SCALAPACK_PVALUE(2.0, -1.0),
        };
        SCALAPACK_PGER_TYPE y[2] = {
            SCALAPACK_PVALUE(-1.0, 0.5),
            SCALAPACK_PVALUE(0.25, -2.0),
        };
        SCALAPACK_PGER_TYPE a[4] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 1.0),
            SCALAPACK_PVALUE(3.0, -1.0),
            SCALAPACK_PVALUE(4.0, 0.5),
        };
        SCALAPACK_PGER_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PGER_FN(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                          desca);

        pger_assert_matrix_close(a, expected, m, n, m, SCALAPACK_PGER_LABEL " zero alpha");
    }
}

static void test_zero_columns_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PGER_LABEL ": n = 0 quick return leaves matrix unchanged");

    {
        int m = 3;
        int n = 0;
        int incx = 1;
        int incy = 1;
        int ix = 1;
        int jx = 1;
        int iy = 1;
        int jy = 1;
        int ia = 1;
        int ja = 1;
        int descx[9] = {0};
        int descy[9] = {0};
        int desca[9] = {0};
        SCALAPACK_PGER_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PGER_TYPE x[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PGER_TYPE y[1] = {SCALAPACK_PVALUE(4.0, 0.0)};
        SCALAPACK_PGER_TYPE a[3] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
            SCALAPACK_PVALUE(7.0, -4.0),
        };
        SCALAPACK_PGER_TYPE expected[3];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PGER_FN(&m, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja,
                          desca);

        for (int row = 0; row < 3; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return A(%d,0)", SCALAPACK_PGER_LABEL, row);
            SCALAPACK_PGER_ASSERT_EQ(a[row], expected[row], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_offsets_and_descriptors_are_ignored();
    test_negative_strides_update_correct_elements();
    test_zero_alpha_is_noop();
    test_zero_columns_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PGER_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
