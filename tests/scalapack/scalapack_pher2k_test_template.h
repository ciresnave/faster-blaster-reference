#ifndef SCALAPACK_PHER2K_FN
#error SCALAPACK_PHER2K_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_LABEL
#error SCALAPACK_PHER2K_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_TYPE
#error SCALAPACK_PHER2K_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_REAL_TYPE
#error SCALAPACK_PHER2K_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_VALUE
#error SCALAPACK_PHER2K_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_REAL
#error SCALAPACK_PHER2K_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_IMAG
#error SCALAPACK_PHER2K_IMAG must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_CONJ
#error SCALAPACK_PHER2K_CONJ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHER2K_ASSERT_EQ
#error SCALAPACK_PHER2K_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PHER2K_TYPE pher2k_term1(const SCALAPACK_PHER2K_TYPE *a, int lda, const SCALAPACK_PHER2K_TYPE *b,
                                          int ldb, char trans, int row, int column, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * SCALAPACK_PHER2K_CONJ(b[column + (index * ldb)]);
    }

    return SCALAPACK_PHER2K_CONJ(a[index + (row * lda)]) * b[index + (column * ldb)];
}

static SCALAPACK_PHER2K_TYPE pher2k_term2(const SCALAPACK_PHER2K_TYPE *a, int lda, const SCALAPACK_PHER2K_TYPE *b,
                                          int ldb, char trans, int row, int column, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * SCALAPACK_PHER2K_CONJ(a[column + (index * lda)]);
    }

    return SCALAPACK_PHER2K_CONJ(b[index + (row * ldb)]) * a[index + (column * lda)];
}

static void pher2k_apply_expected(char uplo, char trans, int n, int k, SCALAPACK_PHER2K_TYPE alpha,
                                  const SCALAPACK_PHER2K_TYPE *a, int lda, const SCALAPACK_PHER2K_TYPE *b, int ldb,
                                  SCALAPACK_PHER2K_REAL_TYPE beta, SCALAPACK_PHER2K_TYPE *c, int ldc) {
    SCALAPACK_PHER2K_TYPE alpha_conj = SCALAPACK_PHER2K_CONJ(alpha);
    int upper = (uplo == 'U' || uplo == 'u');

    for (int column = 0; column < n; ++column) {
        int row_begin = upper ? 0 : column;
        int row_end = upper ? column : (n - 1);

        for (int row = row_begin; row <= row_end; ++row) {
            SCALAPACK_PHER2K_TYPE sum = SCALAPACK_PHER2K_VALUE(0.0, 0.0);
            int c_index = row + (column * ldc);

            for (int index = 0; index < k; ++index) {
                sum += alpha * pher2k_term1(a, lda, b, ldb, trans, row, column, index);
                sum += alpha_conj * pher2k_term2(a, lda, b, ldb, trans, row, column, index);
            }

            if (row == column) {
                c[c_index] = SCALAPACK_PHER2K_VALUE(
                    SCALAPACK_PHER2K_REAL(sum) + (beta * SCALAPACK_PHER2K_REAL(c[c_index])), 0.0);
            } else {
                c[c_index] = sum + (beta * c[c_index]);
            }
        }
    }
}

static void pher2k_assert_matrix_close(const SCALAPACK_PHER2K_TYPE *actual, const SCALAPACK_PHER2K_TYPE *expected,
                                       int n, int ldc, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < n; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s C[%d,%d]", label_prefix, row, column);
            SCALAPACK_PHER2K_ASSERT_EQ(actual[row + (column * ldc)], expected[row + (column * ldc)], label);
        }
    }
}

static void test_upper_no_trans_ignores_offsets_and_enforces_real_diagonal(void) {
    TEST_SUITE(SCALAPACK_PHER2K_LABEL " basic");
    TEST_CASE(SCALAPACK_PHER2K_LABEL ": upper no-trans ignores offsets and keeps diagonal real");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 2;
        int ia = 13;
        int ja = 17;
        int ib = 19;
        int jb = 23;
        int ic = 29;
        int jc = 31;
        int desca[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int descb[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        int descc[9] = {31, 32, 33, 34, 35, 36, 37, 38, 39};
        SCALAPACK_PHER2K_TYPE alpha = SCALAPACK_PHER2K_VALUE(1.25, -0.5);
        SCALAPACK_PHER2K_REAL_TYPE beta = (SCALAPACK_PHER2K_REAL_TYPE)-0.5;
        SCALAPACK_PHER2K_TYPE a[6] = {
            SCALAPACK_PHER2K_VALUE(1.0, 2.0),  SCALAPACK_PHER2K_VALUE(-1.5, 0.5), SCALAPACK_PHER2K_VALUE(0.25, -0.75),
            SCALAPACK_PHER2K_VALUE(2.5, -1.0), SCALAPACK_PHER2K_VALUE(-0.5, 3.0), SCALAPACK_PHER2K_VALUE(1.25, 0.5),
        };
        SCALAPACK_PHER2K_TYPE b[6] = {
            SCALAPACK_PHER2K_VALUE(-0.25, 1.5), SCALAPACK_PHER2K_VALUE(0.75, -1.25), SCALAPACK_PHER2K_VALUE(2.0, 0.5),
            SCALAPACK_PHER2K_VALUE(1.0, -2.0),  SCALAPACK_PHER2K_VALUE(-1.5, 1.0),   SCALAPACK_PHER2K_VALUE(0.5, 2.25),
        };
        SCALAPACK_PHER2K_TYPE c[9] = {
            SCALAPACK_PHER2K_VALUE(0.5, -0.5),   SCALAPACK_PHER2K_VALUE(1.0, 1.5),   SCALAPACK_PHER2K_VALUE(-2.0, 0.25),
            SCALAPACK_PHER2K_VALUE(0.75, -1.25), SCALAPACK_PHER2K_VALUE(-1.0, 2.0),  SCALAPACK_PHER2K_VALUE(2.0, 2.5),
            SCALAPACK_PHER2K_VALUE(4.0, -3.0),   SCALAPACK_PHER2K_VALUE(1.25, 0.75), SCALAPACK_PHER2K_VALUE(-0.25, 1.5),
        };
        SCALAPACK_PHER2K_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pher2k_apply_expected(uplo, trans, n, k, alpha, a, n, b, n, beta, expected, n);

        SCALAPACK_PHER2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                            descc);

        pher2k_assert_matrix_close(c, expected, n, n, SCALAPACK_PHER2K_LABEL " upper no-trans");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C00 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C11 imag cleared");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C22 imag cleared");
    }
}

static void test_lower_conj_trans_uses_k_as_lda_and_ldb(void) {
    TEST_CASE(SCALAPACK_PHER2K_LABEL ": lower conj-trans uses k-sized lda and ldb");

    {
        char uplo = 'L';
        char trans = 'C';
        int n = 3;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHER2K_TYPE alpha = SCALAPACK_PHER2K_VALUE(0.75, 0.25);
        SCALAPACK_PHER2K_REAL_TYPE beta = (SCALAPACK_PHER2K_REAL_TYPE)0.5;
        SCALAPACK_PHER2K_TYPE a[6] = {
            SCALAPACK_PHER2K_VALUE(1.0, -1.0), SCALAPACK_PHER2K_VALUE(0.25, 2.0),  SCALAPACK_PHER2K_VALUE(-2.5, 1.5),
            SCALAPACK_PHER2K_VALUE(3.0, 0.5),  SCALAPACK_PHER2K_VALUE(-1.0, -0.5), SCALAPACK_PHER2K_VALUE(0.75, 2.25),
        };
        SCALAPACK_PHER2K_TYPE b[6] = {
            SCALAPACK_PHER2K_VALUE(-1.5, 0.25), SCALAPACK_PHER2K_VALUE(2.0, -1.0),  SCALAPACK_PHER2K_VALUE(0.5, 1.75),
            SCALAPACK_PHER2K_VALUE(1.25, -0.5), SCALAPACK_PHER2K_VALUE(-0.75, 2.5), SCALAPACK_PHER2K_VALUE(3.0, -1.5),
        };
        SCALAPACK_PHER2K_TYPE c[9] = {
            SCALAPACK_PHER2K_VALUE(0.25, -0.75), SCALAPACK_PHER2K_VALUE(-1.5, 0.5),  SCALAPACK_PHER2K_VALUE(2.0, 1.0),
            SCALAPACK_PHER2K_VALUE(-0.5, 1.5),   SCALAPACK_PHER2K_VALUE(1.25, -2.0), SCALAPACK_PHER2K_VALUE(0.0, 0.5),
            SCALAPACK_PHER2K_VALUE(3.0, -1.0),   SCALAPACK_PHER2K_VALUE(-2.0, 0.25), SCALAPACK_PHER2K_VALUE(0.5, 1.75),
        };
        SCALAPACK_PHER2K_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pher2k_apply_expected(uplo, trans, n, k, alpha, a, k, b, k, beta, expected, n);

        SCALAPACK_PHER2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                            descc);

        pher2k_assert_matrix_close(c, expected, n, n, SCALAPACK_PHER2K_LABEL " lower conj-trans");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C00 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C11 imag lower");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " C22 imag lower");
    }
}

static void test_zero_k_scales_triangle_and_clears_diagonal(void) {
    TEST_CASE(SCALAPACK_PHER2K_LABEL ": k = 0 scales stored triangle and clears diagonal imaginary parts");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 0;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHER2K_TYPE alpha = SCALAPACK_PHER2K_VALUE(2.0, -1.0);
        SCALAPACK_PHER2K_REAL_TYPE beta = (SCALAPACK_PHER2K_REAL_TYPE)-0.5;
        SCALAPACK_PHER2K_TYPE a[1] = {
            SCALAPACK_PHER2K_VALUE(9.0, -7.0),
        };
        SCALAPACK_PHER2K_TYPE b[1] = {
            SCALAPACK_PHER2K_VALUE(-6.0, 5.0),
        };
        SCALAPACK_PHER2K_TYPE c[9] = {
            SCALAPACK_PHER2K_VALUE(1.0, -2.0), SCALAPACK_PHER2K_VALUE(9.0, 9.0),   SCALAPACK_PHER2K_VALUE(8.0, -1.0),
            SCALAPACK_PHER2K_VALUE(0.5, 3.0),  SCALAPACK_PHER2K_VALUE(-1.5, 0.25), SCALAPACK_PHER2K_VALUE(7.0, 2.0),
            SCALAPACK_PHER2K_VALUE(-6.0, 4.0), SCALAPACK_PHER2K_VALUE(3.5, -0.5),  SCALAPACK_PHER2K_VALUE(2.0, -0.5),
        };
        SCALAPACK_PHER2K_TYPE expected[9];

        memcpy(expected, c, sizeof(c));
        pher2k_apply_expected(uplo, trans, n, k, alpha, a, n, b, n, beta, expected, n);

        SCALAPACK_PHER2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                            descc);

        pher2k_assert_matrix_close(c, expected, n, n, SCALAPACK_PHER2K_LABEL " zero k");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[0]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " zero k C00 imag");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[4]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " zero k C11 imag");
        ASSERT_EQ_DBL((double)SCALAPACK_PHER2K_IMAG(c[8]), 0.0, 1.0e-12, SCALAPACK_PHER2K_LABEL " zero k C22 imag");
    }
}

static void test_zero_n_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PHER2K_LABEL ": n = 0 quick return leaves matrix unchanged");

    {
        char uplo = 'L';
        char trans = 'C';
        int n = 0;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHER2K_TYPE alpha = SCALAPACK_PHER2K_VALUE(1.0, 0.5);
        SCALAPACK_PHER2K_REAL_TYPE beta = (SCALAPACK_PHER2K_REAL_TYPE)0.5;
        SCALAPACK_PHER2K_TYPE a[4] = {
            SCALAPACK_PHER2K_VALUE(1.0, 2.0),
            SCALAPACK_PHER2K_VALUE(3.0, 4.0),
            SCALAPACK_PHER2K_VALUE(-1.0, 1.0),
            SCALAPACK_PHER2K_VALUE(2.0, -2.0),
        };
        SCALAPACK_PHER2K_TYPE b[4] = {
            SCALAPACK_PHER2K_VALUE(0.5, -1.0),
            SCALAPACK_PHER2K_VALUE(1.0, 1.5),
            SCALAPACK_PHER2K_VALUE(-0.75, 0.25),
            SCALAPACK_PHER2K_VALUE(2.0, -0.5),
        };
        SCALAPACK_PHER2K_TYPE c[4] = {
            SCALAPACK_PHER2K_VALUE(-1.0, 1.0),
            SCALAPACK_PHER2K_VALUE(2.0, -2.0),
            SCALAPACK_PHER2K_VALUE(3.0, -3.0),
            SCALAPACK_PHER2K_VALUE(4.0, -4.0),
        };
        SCALAPACK_PHER2K_TYPE expected[4];

        memcpy(expected, c, sizeof(c));

        SCALAPACK_PHER2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                            descc);

        pher2k_assert_matrix_close(c, expected, 2, 2, SCALAPACK_PHER2K_LABEL " quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_upper_no_trans_ignores_offsets_and_enforces_real_diagonal();
    test_lower_conj_trans_uses_k_as_lda_and_ldb();
    test_zero_k_scales_triangle_and_clears_diagonal();
    test_zero_n_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PHER2K_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
