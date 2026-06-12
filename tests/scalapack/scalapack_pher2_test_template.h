#ifndef SCALAPACK_PHER2_FN
#error SCALAPACK_PHER2_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_LABEL
#error SCALAPACK_PHER2_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_TYPE
#error SCALAPACK_PHER2_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_VALUE
#error SCALAPACK_PHER2_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_REAL
#error SCALAPACK_PHER2_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_IMAG
#error SCALAPACK_PHER2_IMAG must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_CONJ
#error SCALAPACK_PHER2_CONJ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2_ASSERT_EQ
#error SCALAPACK_PHER2_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pher2_apply_expected(char uplo, int n, SCALAPACK_PHER2_TYPE alpha, const SCALAPACK_PHER2_TYPE *x, int incx,
                                 const SCALAPACK_PHER2_TYPE *y, int incy, SCALAPACK_PHER2_TYPE *a, int lda) {
    SCALAPACK_PHER2_TYPE alpha_conj = SCALAPACK_PHER2_CONJ(alpha);
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_i_index = x_start;
    int y_i_index = y_start;
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        SCALAPACK_PHER2_TYPE x_i = x[x_i_index];
        SCALAPACK_PHER2_TYPE y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int column_begin = upper ? row : 0;
        int column_end = upper ? n : (row + 1);

        for (int column = column_begin; column < column_end; ++column) {
            int a_index = row + (column * lda);
            SCALAPACK_PHER2_TYPE update = (alpha * x_i * SCALAPACK_PHER2_CONJ(y[y_j_index])) +
                                          (alpha_conj * y_i * SCALAPACK_PHER2_CONJ(x[x_j_index]));

            if (row == column) {
                a[a_index] =
                    SCALAPACK_PHER2_VALUE(SCALAPACK_PHER2_REAL(a[a_index]) + SCALAPACK_PHER2_REAL(update), 0.0);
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

static void pher2_assert_matrix_close(const SCALAPACK_PHER2_TYPE *actual, const SCALAPACK_PHER2_TYPE *expected, int n,
                                      int lda, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", label_prefix, row, column);
            SCALAPACK_PHER2_ASSERT_EQ(actual[row + (column * lda)], expected[row + (column * lda)], label);
        }
    }
}

static void test_upper_ignores_offsets_and_enforces_real_diagonal(void) {
    TEST_SUITE(SCALAPACK_PHER2_LABEL " basic");
    TEST_CASE(SCALAPACK_PHER2_LABEL ": upper ignores offsets and keeps diagonal real");

    {
        char uplo = 'U';
        int n = 2;
        int ix = 13;
        int jx = 17;
        int iy = 19;
        int jy = 23;
        int ia = 29;
        int ja = 31;
        int incx = 1;
        int incy = 1;
        int descx[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int descy[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        int desca[9] = {31, 32, 33, 34, 35, 36, 37, 38, 39};
        SCALAPACK_PHER2_TYPE alpha = SCALAPACK_PHER2_VALUE(1.0, 2.0);
        SCALAPACK_PHER2_TYPE x[2] = {
            SCALAPACK_PHER2_VALUE(1.0, -1.0),
            SCALAPACK_PHER2_VALUE(2.0, 0.5),
        };
        SCALAPACK_PHER2_TYPE y[2] = {
            SCALAPACK_PHER2_VALUE(-0.5, 1.0),
            SCALAPACK_PHER2_VALUE(3.0, -2.0),
        };
        SCALAPACK_PHER2_TYPE a[4] = {
            SCALAPACK_PHER2_VALUE(2.0, 5.0),
            SCALAPACK_PHER2_VALUE(8.0, 3.0),
            SCALAPACK_PHER2_VALUE(1.0, -4.0),
            SCALAPACK_PHER2_VALUE(6.0, -7.0),
        };
        SCALAPACK_PHER2_TYPE expected[4];

        memcpy(expected, a, sizeof(a));
        pher2_apply_expected(uplo, n, alpha, x, incx, y, incy, expected, n);

        SCALAPACK_PHER2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        pher2_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER2_LABEL " upper");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2_IMAG(a[0]), 0.0, 1.0e-12, SCALAPACK_PHER2_LABEL " A00 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2_IMAG(a[3]), 0.0, 1.0e-12, SCALAPACK_PHER2_LABEL " A11 imag cleared");
    }
}

static void test_lower_supports_negative_strides(void) {
    TEST_CASE(SCALAPACK_PHER2_LABEL ": lower supports negative strides");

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
        SCALAPACK_PHER2_TYPE alpha = SCALAPACK_PHER2_VALUE(-0.75, 0.5);
        SCALAPACK_PHER2_TYPE x[3] = {
            SCALAPACK_PHER2_VALUE(2.0, -1.0),
            SCALAPACK_PHER2_VALUE(-1.0, 0.25),
            SCALAPACK_PHER2_VALUE(0.5, 1.5),
        };
        SCALAPACK_PHER2_TYPE y[3] = {
            SCALAPACK_PHER2_VALUE(1.5, 0.5),
            SCALAPACK_PHER2_VALUE(-2.0, -1.0),
            SCALAPACK_PHER2_VALUE(3.0, 0.25),
        };
        SCALAPACK_PHER2_TYPE a[9] = {
            SCALAPACK_PHER2_VALUE(1.0, 3.0),  SCALAPACK_PHER2_VALUE(7.0, 1.0),  SCALAPACK_PHER2_VALUE(8.0, -2.0),
            SCALAPACK_PHER2_VALUE(2.0, -1.0), SCALAPACK_PHER2_VALUE(4.0, 5.0),  SCALAPACK_PHER2_VALUE(9.0, 0.5),
            SCALAPACK_PHER2_VALUE(-3.0, 2.0), SCALAPACK_PHER2_VALUE(6.0, -4.0), SCALAPACK_PHER2_VALUE(5.0, -6.0),
        };
        SCALAPACK_PHER2_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        pher2_apply_expected(uplo, n, alpha, x, incx, y, incy, expected, n);

        SCALAPACK_PHER2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        pher2_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER2_LABEL " lower neg stride");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2_IMAG(a[0]), 0.0, 1.0e-12, SCALAPACK_PHER2_LABEL " A00 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2_IMAG(a[4]), 0.0, 1.0e-12, SCALAPACK_PHER2_LABEL " A11 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2_IMAG(a[8]), 0.0, 1.0e-12, SCALAPACK_PHER2_LABEL " A22 imag lower");
    }
}

static void test_zero_alpha_is_noop(void) {
    TEST_CASE(SCALAPACK_PHER2_LABEL ": zero alpha is a no-op");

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
        SCALAPACK_PHER2_TYPE alpha = SCALAPACK_PHER2_VALUE(0.0, 0.0);
        SCALAPACK_PHER2_TYPE x[2] = {
            SCALAPACK_PHER2_VALUE(1.0, 2.0),
            SCALAPACK_PHER2_VALUE(3.0, 4.0),
        };
        SCALAPACK_PHER2_TYPE y[2] = {
            SCALAPACK_PHER2_VALUE(-1.0, 1.0),
            SCALAPACK_PHER2_VALUE(2.0, -2.0),
        };
        SCALAPACK_PHER2_TYPE a[4] = {
            SCALAPACK_PHER2_VALUE(1.0, 2.0),
            SCALAPACK_PHER2_VALUE(3.0, 4.0),
            SCALAPACK_PHER2_VALUE(5.0, 6.0),
            SCALAPACK_PHER2_VALUE(7.0, 8.0),
        };
        SCALAPACK_PHER2_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PHER2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        pher2_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER2_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PHER2_LABEL ": n = 0 quick return leaves matrix unchanged");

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
        SCALAPACK_PHER2_TYPE alpha = SCALAPACK_PHER2_VALUE(1.0, -1.0);
        SCALAPACK_PHER2_TYPE x[2] = {
            SCALAPACK_PHER2_VALUE(1.0, 2.0),
            SCALAPACK_PHER2_VALUE(3.0, 4.0),
        };
        SCALAPACK_PHER2_TYPE y[2] = {
            SCALAPACK_PHER2_VALUE(-1.0, 1.0),
            SCALAPACK_PHER2_VALUE(2.0, -2.0),
        };
        SCALAPACK_PHER2_TYPE a[4] = {
            SCALAPACK_PHER2_VALUE(-1.0, 1.0),
            SCALAPACK_PHER2_VALUE(2.0, -2.0),
            SCALAPACK_PHER2_VALUE(3.0, -3.0),
            SCALAPACK_PHER2_VALUE(4.0, -4.0),
        };
        SCALAPACK_PHER2_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PHER2_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, y, &iy, &jy, descy, &incy, a, &ia, &ja, desca);

        pher2_assert_matrix_close(a, expected, 2, 2, SCALAPACK_PHER2_LABEL " quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_upper_ignores_offsets_and_enforces_real_diagonal();
    test_lower_supports_negative_strides();
    test_zero_alpha_is_noop();
    test_zero_length_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PHER2_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
