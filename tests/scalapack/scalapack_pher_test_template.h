#ifndef SCALAPACK_PHER_FN
#error SCALAPACK_PHER_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_LABEL
#error SCALAPACK_PHER_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_TYPE
#error SCALAPACK_PHER_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_REAL_TYPE
#error SCALAPACK_PHER_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_VALUE
#error SCALAPACK_PHER_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_REAL
#error SCALAPACK_PHER_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_IMAG
#error SCALAPACK_PHER_IMAG must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_CONJ
#error SCALAPACK_PHER_CONJ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER_ASSERT_EQ
#error SCALAPACK_PHER_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static void pher_apply_expected(char uplo, int n, SCALAPACK_PHER_REAL_TYPE alpha, const SCALAPACK_PHER_TYPE *x,
                                int incx, SCALAPACK_PHER_TYPE *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int x_i_index = x_start;
    int upper = (uplo == 'U' || uplo == 'u');

    for (int row = 0; row < n; ++row) {
        SCALAPACK_PHER_TYPE x_i = x[x_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int column_begin = upper ? row : 0;
        int column_end = upper ? n : (row + 1);

        for (int column = column_begin; column < column_end; ++column) {
            int a_index = row + (column * lda);
            SCALAPACK_PHER_TYPE update = alpha * x_i * SCALAPACK_PHER_CONJ(x[x_j_index]);

            if (row == column) {
                a[a_index] = SCALAPACK_PHER_VALUE(SCALAPACK_PHER_REAL(a[a_index]) + SCALAPACK_PHER_REAL(update), 0.0);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
        }

        x_i_index += incx;
    }
}

static void pher_assert_matrix_close(const SCALAPACK_PHER_TYPE *actual, const SCALAPACK_PHER_TYPE *expected, int n,
                                     int lda, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", label_prefix, row, column);
            SCALAPACK_PHER_ASSERT_EQ(actual[row + (column * lda)], expected[row + (column * lda)], label);
        }
    }
}

static void test_upper_ignores_offsets_and_enforces_real_diagonal(void) {
    TEST_SUITE(SCALAPACK_PHER_LABEL " basic");
    TEST_CASE(SCALAPACK_PHER_LABEL ": upper ignores offsets and keeps diagonal real");

    {
        char uplo = 'U';
        int n = 2;
        int ix = 17;
        int jx = 19;
        int ia = 23;
        int ja = 29;
        int incx = 1;
        int descx[9] = {31, 32, 33, 34, 35, 36, 37, 38, 39};
        int desca[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        SCALAPACK_PHER_REAL_TYPE alpha = (SCALAPACK_PHER_REAL_TYPE)2.0;
        SCALAPACK_PHER_TYPE x[2] = {
            SCALAPACK_PHER_VALUE(1.0, 1.0),
            SCALAPACK_PHER_VALUE(2.0, -1.0),
        };
        SCALAPACK_PHER_TYPE a[4] = {
            SCALAPACK_PHER_VALUE(3.0, 7.0),
            SCALAPACK_PHER_VALUE(9.0, 9.0),
            SCALAPACK_PHER_VALUE(1.0, -1.0),
            SCALAPACK_PHER_VALUE(4.0, -2.0),
        };
        SCALAPACK_PHER_TYPE expected[4];

        memcpy(expected, a, sizeof(a));
        pher_apply_expected(uplo, n, alpha, x, incx, expected, n);

        SCALAPACK_PHER_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        pher_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER_LABEL " upper");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER_IMAG(a[0]), 0.0, 1.0e-12, SCALAPACK_PHER_LABEL " A00 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER_IMAG(a[3]), 0.0, 1.0e-12, SCALAPACK_PHER_LABEL " A11 imag cleared");
    }
}

static void test_lower_supports_negative_stride(void) {
    TEST_CASE(SCALAPACK_PHER_LABEL ": lower supports negative stride");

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
        SCALAPACK_PHER_REAL_TYPE alpha = (SCALAPACK_PHER_REAL_TYPE)1.5;
        SCALAPACK_PHER_TYPE x[3] = {
            SCALAPACK_PHER_VALUE(3.0, -1.0),
            SCALAPACK_PHER_VALUE(2.0, 1.0),
            SCALAPACK_PHER_VALUE(1.0, 2.0),
        };
        SCALAPACK_PHER_TYPE a[9] = {
            SCALAPACK_PHER_VALUE(1.0, 4.0),
            SCALAPACK_PHER_VALUE(7.0, 1.0),
            SCALAPACK_PHER_VALUE(8.0, 2.0),
            SCALAPACK_PHER_VALUE(2.0, -3.0),
            SCALAPACK_PHER_VALUE(3.0, 5.0),
            SCALAPACK_PHER_VALUE(9.0, 0.5),
            SCALAPACK_PHER_VALUE(-1.0, 0.25),
            SCALAPACK_PHER_VALUE(4.0, -2.0),
            SCALAPACK_PHER_VALUE(5.0, -6.0),
        };
        SCALAPACK_PHER_TYPE expected[9];

        memcpy(expected, a, sizeof(a));
        pher_apply_expected(uplo, n, alpha, x, incx, expected, n);

        SCALAPACK_PHER_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        pher_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER_LABEL " lower neg stride");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER_IMAG(a[0]), 0.0, 1.0e-12, SCALAPACK_PHER_LABEL " A00 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER_IMAG(a[4]), 0.0, 1.0e-12, SCALAPACK_PHER_LABEL " A11 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER_IMAG(a[8]), 0.0, 1.0e-12, SCALAPACK_PHER_LABEL " A22 imag lower");
    }
}

static void test_zero_alpha_is_noop(void) {
    TEST_CASE(SCALAPACK_PHER_LABEL ": zero alpha is a no-op");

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
        SCALAPACK_PHER_REAL_TYPE alpha = (SCALAPACK_PHER_REAL_TYPE)0.0;
        SCALAPACK_PHER_TYPE x[2] = {
            SCALAPACK_PHER_VALUE(2.0, -1.0),
            SCALAPACK_PHER_VALUE(-3.0, 4.0),
        };
        SCALAPACK_PHER_TYPE a[4] = {
            SCALAPACK_PHER_VALUE(1.0, 2.0),
            SCALAPACK_PHER_VALUE(3.0, 4.0),
            SCALAPACK_PHER_VALUE(5.0, 6.0),
            SCALAPACK_PHER_VALUE(7.0, 8.0),
        };
        SCALAPACK_PHER_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PHER_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        pher_assert_matrix_close(a, expected, n, n, SCALAPACK_PHER_LABEL " zero alpha");
    }
}

static void test_zero_length_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PHER_LABEL ": n = 0 quick return leaves matrix unchanged");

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
        SCALAPACK_PHER_REAL_TYPE alpha = (SCALAPACK_PHER_REAL_TYPE)1.0;
        SCALAPACK_PHER_TYPE x[2] = {
            SCALAPACK_PHER_VALUE(1.0, 2.0),
            SCALAPACK_PHER_VALUE(3.0, 4.0),
        };
        SCALAPACK_PHER_TYPE a[4] = {
            SCALAPACK_PHER_VALUE(-1.0, 1.0),
            SCALAPACK_PHER_VALUE(2.0, -2.0),
            SCALAPACK_PHER_VALUE(3.0, -3.0),
            SCALAPACK_PHER_VALUE(4.0, -4.0),
        };
        SCALAPACK_PHER_TYPE expected[4];

        memcpy(expected, a, sizeof(a));

        SCALAPACK_PHER_FN(&uplo, &n, &alpha, x, &ix, &jx, descx, &incx, a, &ia, &ja, desca);

        pher_assert_matrix_close(a, expected, 2, 2, SCALAPACK_PHER_LABEL " quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_upper_ignores_offsets_and_enforces_real_diagonal();
    test_lower_supports_negative_stride();
    test_zero_alpha_is_noop();
    test_zero_length_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PHER_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
