#ifndef SCALAPACK_PHERK_FN
#error SCALAPACK_PHERK_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_LABEL
#error SCALAPACK_PHERK_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_TYPE
#error SCALAPACK_PHERK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_REAL_TYPE
#error SCALAPACK_PHERK_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_VALUE
#error SCALAPACK_PHERK_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_REAL
#error SCALAPACK_PHERK_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_IMAG
#error SCALAPACK_PHERK_IMAG must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_CONJ
#error SCALAPACK_PHERK_CONJ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHERK_ASSERT_EQ
#error SCALAPACK_PHERK_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PHERK_TYPE pherk_product(const SCALAPACK_PHERK_TYPE *a, int lda, char trans, int row, int column,
                                          int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * SCALAPACK_PHERK_CONJ(a[column + (index * lda)]);
    }

    return SCALAPACK_PHERK_CONJ(a[index + (row * lda)]) * a[index + (column * lda)];
}

static void pherk_apply_expected(char uplo, char trans, int n, int k, SCALAPACK_PHERK_REAL_TYPE alpha,
                                 const SCALAPACK_PHERK_TYPE *a, int lda, SCALAPACK_PHERK_REAL_TYPE beta,
                                 SCALAPACK_PHERK_TYPE *c, int ldc) {
    int upper = (uplo == 'U' || uplo == 'u');

    for (int column = 0; column < n; ++column) {
        int row_begin = upper ? 0 : column;
        int row_end = upper ? column : (n - 1);

        for (int row = row_begin; row <= row_end; ++row) {
            SCALAPACK_PHERK_TYPE sum = SCALAPACK_PHERK_VALUE(0.0, 0.0);
            int c_index = row + (column * ldc);

            for (int index = 0; index < k; ++index) {
                sum += pherk_product(a, lda, trans, row, column, index);
            }

            if (row == column) {
                c[c_index] = SCALAPACK_PHERK_VALUE(
                    (alpha * SCALAPACK_PHERK_REAL(sum)) + (beta * SCALAPACK_PHERK_REAL(c[c_index])), 0.0);
            } else {
                c[c_index] = (alpha * sum) + (beta * c[c_index]);
            }
        }
    }
}

static void pherk_assert_matrix_close(const SCALAPACK_PHERK_TYPE *actual, const SCALAPACK_PHERK_TYPE *expected, int n,
                                      int ldc, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s C[%d,%d]", label_prefix, row, column);
            SCALAPACK_PHERK_ASSERT_EQ(actual[row + (column * ldc)], expected[row + (column * ldc)], label);
        }
    }
}

static void test_upper_no_trans_ignores_offsets_and_enforces_real_diagonal(void) {
    TEST_SUITE(SCALAPACK_PHERK_LABEL " basic");
    TEST_CASE(SCALAPACK_PHERK_LABEL ": upper no-trans ignores offsets and keeps diagonal real");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 2;
        int ia = 13;
        int ja = 17;
        int ic = 19;
        int jc = 23;
        int desca[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int descc[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        SCALAPACK_PHERK_REAL_TYPE alpha = (SCALAPACK_PHERK_REAL_TYPE)1.25;
        SCALAPACK_PHERK_REAL_TYPE beta = (SCALAPACK_PHERK_REAL_TYPE)-0.5;
        SCALAPACK_PHERK_TYPE a[6] = {
            SCALAPACK_PHERK_VALUE(1.0, 2.0),  SCALAPACK_PHERK_VALUE(-1.5, 0.5), SCALAPACK_PHERK_VALUE(0.25, -0.75),
            SCALAPACK_PHERK_VALUE(2.5, -1.0), SCALAPACK_PHERK_VALUE(-0.5, 3.0), SCALAPACK_PHERK_VALUE(1.25, 0.5),
        };
        SCALAPACK_PHERK_TYPE c[9] = {
            SCALAPACK_PHERK_VALUE(0.5, -0.5),   SCALAPACK_PHERK_VALUE(1.0, 1.5),   SCALAPACK_PHERK_VALUE(-2.0, 0.25),
            SCALAPACK_PHERK_VALUE(0.75, -1.25), SCALAPACK_PHERK_VALUE(-1.0, 2.0),  SCALAPACK_PHERK_VALUE(2.0, 2.5),
            SCALAPACK_PHERK_VALUE(4.0, -3.0),   SCALAPACK_PHERK_VALUE(1.25, 0.75), SCALAPACK_PHERK_VALUE(-0.25, 1.5),
        };
        SCALAPACK_PHERK_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pherk_apply_expected(uplo, trans, n, k, alpha, a, n, beta, expected, n);

        SCALAPACK_PHERK_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);

        pherk_assert_matrix_close(c, expected, n, n, SCALAPACK_PHERK_LABEL " upper no-trans");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C00 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C11 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C22 imag cleared");
    }
}

static void test_lower_conj_trans_uses_k_as_lda(void) {
    TEST_CASE(SCALAPACK_PHERK_LABEL ": lower conj-trans uses k-sized lda");

    {
        char uplo = 'L';
        char trans = 'C';
        int n = 3;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHERK_REAL_TYPE alpha = (SCALAPACK_PHERK_REAL_TYPE)0.75;
        SCALAPACK_PHERK_REAL_TYPE beta = (SCALAPACK_PHERK_REAL_TYPE)0.5;
        SCALAPACK_PHERK_TYPE a[6] = {
            SCALAPACK_PHERK_VALUE(1.0, -1.0), SCALAPACK_PHERK_VALUE(0.25, 2.0),  SCALAPACK_PHERK_VALUE(-2.5, 1.5),
            SCALAPACK_PHERK_VALUE(3.0, 0.5),  SCALAPACK_PHERK_VALUE(-1.0, -0.5), SCALAPACK_PHERK_VALUE(0.75, 2.25),
        };
        SCALAPACK_PHERK_TYPE c[9] = {
            SCALAPACK_PHERK_VALUE(0.25, -0.75), SCALAPACK_PHERK_VALUE(-1.5, 0.5),  SCALAPACK_PHERK_VALUE(2.0, 1.0),
            SCALAPACK_PHERK_VALUE(-0.5, 1.5),   SCALAPACK_PHERK_VALUE(1.25, -2.0), SCALAPACK_PHERK_VALUE(0.0, 0.5),
            SCALAPACK_PHERK_VALUE(3.0, -1.0),   SCALAPACK_PHERK_VALUE(-2.0, 0.25), SCALAPACK_PHERK_VALUE(0.5, 1.75),
        };
        SCALAPACK_PHERK_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pherk_apply_expected(uplo, trans, n, k, alpha, a, k, beta, expected, n);

        SCALAPACK_PHERK_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);

        pherk_assert_matrix_close(c, expected, n, n, SCALAPACK_PHERK_LABEL " lower conj-trans");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C00 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C11 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " C22 imag lower");
    }
}

static void test_zero_k_scales_triangle_and_clears_diagonal(void) {
    TEST_CASE(SCALAPACK_PHERK_LABEL ": k = 0 scales stored triangle and clears diagonal imaginary parts");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 0;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHERK_REAL_TYPE alpha = (SCALAPACK_PHERK_REAL_TYPE)2.0;
        SCALAPACK_PHERK_REAL_TYPE beta = (SCALAPACK_PHERK_REAL_TYPE)-0.5;
        SCALAPACK_PHERK_TYPE a[1] = {
            SCALAPACK_PHERK_VALUE(9.0, -7.0),
        };
        SCALAPACK_PHERK_TYPE c[9] = {
            SCALAPACK_PHERK_VALUE(1.0, -2.0), SCALAPACK_PHERK_VALUE(9.0, 9.0),   SCALAPACK_PHERK_VALUE(8.0, -1.0),
            SCALAPACK_PHERK_VALUE(0.5, 3.0),  SCALAPACK_PHERK_VALUE(-1.5, 0.25), SCALAPACK_PHERK_VALUE(7.0, 2.0),
            SCALAPACK_PHERK_VALUE(-6.0, 4.0), SCALAPACK_PHERK_VALUE(3.5, -0.5),  SCALAPACK_PHERK_VALUE(2.0, -0.5),
        };
        SCALAPACK_PHERK_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pherk_apply_expected(uplo, trans, n, k, alpha, a, n, beta, expected, n);

        SCALAPACK_PHERK_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);

        pherk_assert_matrix_close(c, expected, n, n, SCALAPACK_PHERK_LABEL " zero k");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " zero k C00 imag");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " zero k C11 imag");
        ASSERT_EQ_DBL((double)SCALAPACK_PHERK_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHERK_LABEL " zero k C22 imag");
    }
}

static void test_zero_n_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PHERK_LABEL ": n = 0 quick return leaves matrix unchanged");

    {
        char uplo = 'L';
        char trans = 'C';
        int n = 0;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHERK_REAL_TYPE alpha = (SCALAPACK_PHERK_REAL_TYPE)1.0;
        SCALAPACK_PHERK_REAL_TYPE beta = (SCALAPACK_PHERK_REAL_TYPE)0.5;
        SCALAPACK_PHERK_TYPE a[4] = {
            SCALAPACK_PHERK_VALUE(1.0, 2.0),
            SCALAPACK_PHERK_VALUE(3.0, 4.0),
            SCALAPACK_PHERK_VALUE(-1.0, 1.0),
            SCALAPACK_PHERK_VALUE(2.0, -2.0),
        };
        SCALAPACK_PHERK_TYPE c[4] = {
            SCALAPACK_PHERK_VALUE(-1.0, 1.0),
            SCALAPACK_PHERK_VALUE(2.0, -2.0),
            SCALAPACK_PHERK_VALUE(3.0, -3.0),
            SCALAPACK_PHERK_VALUE(4.0, -4.0),
        };
        SCALAPACK_PHERK_TYPE expected[4];

        memcpy(expected, c, sizeof(c));

        SCALAPACK_PHERK_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, &beta, c, &ic, &jc, descc);

        pherk_assert_matrix_close(c, expected, 2, 2, SCALAPACK_PHERK_LABEL " quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_upper_no_trans_ignores_offsets_and_enforces_real_diagonal();
    test_lower_conj_trans_uses_k_as_lda();
    test_zero_k_scales_triangle_and_clears_diagonal();
    test_zero_n_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PHERK_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
