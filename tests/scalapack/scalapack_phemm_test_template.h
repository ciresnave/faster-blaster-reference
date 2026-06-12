#ifndef SCALAPACK_PHEMM_FN
#error SCALAPACK_PHEMM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_LABEL
#error SCALAPACK_PHEMM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_TYPE
#error SCALAPACK_PHEMM_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_VALUE
#error SCALAPACK_PHEMM_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_REAL
#error SCALAPACK_PHEMM_REAL must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_ASSERT_EQ
#error SCALAPACK_PHEMM_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PHEMM_CONJ
#error SCALAPACK_PHEMM_CONJ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PHEMM_TYPE phemm_hermitian_entry(const SCALAPACK_PHEMM_TYPE *a, int lda, int upper, int row,
                                                  int column) {
    if (row == column) {
        return SCALAPACK_PHEMM_VALUE(SCALAPACK_PHEMM_REAL(a[row + (column * lda)]), 0.0);
    }

    if (upper) {
        return (row < column) ? a[row + (column * lda)] : SCALAPACK_PHEMM_CONJ(a[column + (row * lda)]);
    }

    return (row > column) ? a[row + (column * lda)] : SCALAPACK_PHEMM_CONJ(a[column + (row * lda)]);
}

static void phemm_apply_expected(char side, char uplo, int m, int n, SCALAPACK_PHEMM_TYPE alpha,
                                 const SCALAPACK_PHEMM_TYPE *a, int lda, const SCALAPACK_PHEMM_TYPE *b, int ldb,
                                 SCALAPACK_PHEMM_TYPE beta, SCALAPACK_PHEMM_TYPE *c, int ldc) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < m; ++row) {
            SCALAPACK_PHEMM_TYPE sum = SCALAPACK_PHEMM_VALUE(0.0, 0.0);
            int c_index = row + (column * ldc);

            if (left) {
                for (int inner = 0; inner < m; ++inner) {
                    sum += phemm_hermitian_entry(a, lda, upper, row, inner) * b[inner + (column * ldb)];
                }
            } else {
                for (int inner = 0; inner < n; ++inner) {
                    sum += b[row + (inner * ldb)] * phemm_hermitian_entry(a, lda, upper, inner, column);
                }
            }

            c[c_index] = (alpha * sum) + (beta * c[c_index]);
        }
    }
}

static void phemm_assert_matrix_close(const SCALAPACK_PHEMM_TYPE *actual, const SCALAPACK_PHEMM_TYPE *expected, int m,
                                      int n, int ldc, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s C[%d,%d]", label_prefix, row, column);
            SCALAPACK_PHEMM_ASSERT_EQ(actual[row + (column * ldc)], expected[row + (column * ldc)], label);
        }
    }
}

static void test_left_upper_ignores_offsets_and_uses_m_sized_lda(void) {
    TEST_SUITE(SCALAPACK_PHEMM_LABEL " basic");
    TEST_CASE(SCALAPACK_PHEMM_LABEL ": left upper ignores offsets and uses m-sized lda");

    {
        char side = 'L';
        char uplo = 'U';
        int m = 3;
        int n = 2;
        int ia = 13;
        int ja = 17;
        int ib = 19;
        int jb = 23;
        int ic = 29;
        int jc = 31;
        int desca[9] = {11, 12, 13, 14, 15, 16, 17, 18, 19};
        int descb[9] = {21, 22, 23, 24, 25, 26, 27, 28, 29};
        int descc[9] = {31, 32, 33, 34, 35, 36, 37, 38, 39};
        SCALAPACK_PHEMM_TYPE alpha = SCALAPACK_PHEMM_VALUE(1.25, -0.5);
        SCALAPACK_PHEMM_TYPE beta = SCALAPACK_PHEMM_VALUE(-0.75, 0.25);
        SCALAPACK_PHEMM_TYPE a[9] = {
            SCALAPACK_PHEMM_VALUE(6.0, 9.0),  SCALAPACK_PHEMM_VALUE(50.0, -10.0), SCALAPACK_PHEMM_VALUE(-30.0, 20.0),
            SCALAPACK_PHEMM_VALUE(1.0, 2.0),  SCALAPACK_PHEMM_VALUE(5.0, -7.0),   SCALAPACK_PHEMM_VALUE(11.0, 8.0),
            SCALAPACK_PHEMM_VALUE(-0.5, 1.5), SCALAPACK_PHEMM_VALUE(2.0, -3.0),   SCALAPACK_PHEMM_VALUE(4.0, 12.0),
        };
        SCALAPACK_PHEMM_TYPE b[6] = {
            SCALAPACK_PHEMM_VALUE(1.0, 0.5),   SCALAPACK_PHEMM_VALUE(-2.0, 1.0), SCALAPACK_PHEMM_VALUE(0.75, -1.5),
            SCALAPACK_PHEMM_VALUE(3.0, -0.25), SCALAPACK_PHEMM_VALUE(-1.0, 2.0), SCALAPACK_PHEMM_VALUE(2.5, 1.5),
        };
        SCALAPACK_PHEMM_TYPE c[6] = {
            SCALAPACK_PHEMM_VALUE(0.5, 0.75), SCALAPACK_PHEMM_VALUE(-1.0, 2.0),  SCALAPACK_PHEMM_VALUE(3.0, -1.0),
            SCALAPACK_PHEMM_VALUE(2.0, 0.25), SCALAPACK_PHEMM_VALUE(-0.5, -1.5), SCALAPACK_PHEMM_VALUE(1.5, 0.5),
        };
        SCALAPACK_PHEMM_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        phemm_apply_expected(side, uplo, m, n, alpha, a, m, b, m, beta, expected, m);

        SCALAPACK_PHEMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        phemm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PHEMM_LABEL " left upper");
    }
}

static void test_right_lower_uses_n_sized_lda_and_m_sized_ldb_ldc(void) {
    TEST_CASE(SCALAPACK_PHEMM_LABEL ": right lower uses n-sized lda and m-sized ldb/ldc");

    {
        char side = 'R';
        char uplo = 'L';
        int m = 2;
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHEMM_TYPE alpha = SCALAPACK_PHEMM_VALUE(-0.5, 1.0);
        SCALAPACK_PHEMM_TYPE beta = SCALAPACK_PHEMM_VALUE(0.75, -0.25);
        SCALAPACK_PHEMM_TYPE a[9] = {
            SCALAPACK_PHEMM_VALUE(2.0, 4.0),   SCALAPACK_PHEMM_VALUE(1.0, -2.0),  SCALAPACK_PHEMM_VALUE(-0.5, 1.0),
            SCALAPACK_PHEMM_VALUE(40.0, 8.0),  SCALAPACK_PHEMM_VALUE(3.0, 6.0),   SCALAPACK_PHEMM_VALUE(2.5, -0.75),
            SCALAPACK_PHEMM_VALUE(-12.0, 7.0), SCALAPACK_PHEMM_VALUE(15.0, -9.0), SCALAPACK_PHEMM_VALUE(5.0, -3.0),
        };
        SCALAPACK_PHEMM_TYPE b[6] = {
            SCALAPACK_PHEMM_VALUE(1.0, -1.0), SCALAPACK_PHEMM_VALUE(0.25, 2.0),  SCALAPACK_PHEMM_VALUE(-2.5, 1.5),
            SCALAPACK_PHEMM_VALUE(3.0, 0.5),  SCALAPACK_PHEMM_VALUE(-1.0, -0.5), SCALAPACK_PHEMM_VALUE(0.75, 2.25),
        };
        SCALAPACK_PHEMM_TYPE c[6] = {
            SCALAPACK_PHEMM_VALUE(0.25, -0.75), SCALAPACK_PHEMM_VALUE(-1.5, 0.5),  SCALAPACK_PHEMM_VALUE(2.0, 1.0),
            SCALAPACK_PHEMM_VALUE(-0.5, 1.5),   SCALAPACK_PHEMM_VALUE(1.25, -2.0), SCALAPACK_PHEMM_VALUE(0.0, 0.5),
        };
        SCALAPACK_PHEMM_TYPE expected[6];

        memcpy(expected, c, sizeof(c));
        phemm_apply_expected(side, uplo, m, n, alpha, a, n, b, m, beta, expected, m);

        SCALAPACK_PHEMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        phemm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PHEMM_LABEL " right lower");
    }
}

static void test_alpha_zero_reduces_to_beta_scaling(void) {
    TEST_CASE(SCALAPACK_PHEMM_LABEL ": alpha zero reduces to beta scaling");

    {
        char side = 'L';
        char uplo = 'U';
        int m = 2;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHEMM_TYPE alpha = SCALAPACK_PHEMM_VALUE(0.0, 0.0);
        SCALAPACK_PHEMM_TYPE beta = SCALAPACK_PHEMM_VALUE(-0.5, 0.75);
        SCALAPACK_PHEMM_TYPE a[4] = {
            SCALAPACK_PHEMM_VALUE(4.0, 3.0),
            SCALAPACK_PHEMM_VALUE(0.0, 0.0),
            SCALAPACK_PHEMM_VALUE(2.0, -1.0),
            SCALAPACK_PHEMM_VALUE(5.0, 7.0),
        };
        SCALAPACK_PHEMM_TYPE b[4] = {
            SCALAPACK_PHEMM_VALUE(1.0, -0.5),
            SCALAPACK_PHEMM_VALUE(2.0, 1.0),
            SCALAPACK_PHEMM_VALUE(-1.0, 3.0),
            SCALAPACK_PHEMM_VALUE(0.5, -2.5),
        };
        SCALAPACK_PHEMM_TYPE c[4] = {
            SCALAPACK_PHEMM_VALUE(1.0, -2.0),
            SCALAPACK_PHEMM_VALUE(0.5, 3.0),
            SCALAPACK_PHEMM_VALUE(-1.5, 0.25),
            SCALAPACK_PHEMM_VALUE(2.0, -0.5),
        };
        SCALAPACK_PHEMM_TYPE expected[4];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 4; ++index) {
            expected[index] = beta * expected[index];
        }

        SCALAPACK_PHEMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        phemm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PHEMM_LABEL " alpha zero");
    }
}

static void test_zero_rows_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE(SCALAPACK_PHEMM_LABEL ": m = 0 quick return leaves matrix unchanged");

    {
        char side = 'R';
        char uplo = 'L';
        int m = 0;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PHEMM_TYPE alpha = SCALAPACK_PHEMM_VALUE(1.0, 0.0);
        SCALAPACK_PHEMM_TYPE beta = SCALAPACK_PHEMM_VALUE(0.5, -0.25);
        SCALAPACK_PHEMM_TYPE a[4] = {
            SCALAPACK_PHEMM_VALUE(2.0, 9.0),
            SCALAPACK_PHEMM_VALUE(1.0, -2.0),
            SCALAPACK_PHEMM_VALUE(0.0, 0.0),
            SCALAPACK_PHEMM_VALUE(5.0, -4.0),
        };
        SCALAPACK_PHEMM_TYPE b[4] = {
            SCALAPACK_PHEMM_VALUE(1.0, -0.5),
            SCALAPACK_PHEMM_VALUE(2.0, 1.0),
            SCALAPACK_PHEMM_VALUE(-1.0, 3.0),
            SCALAPACK_PHEMM_VALUE(0.5, -2.5),
        };
        SCALAPACK_PHEMM_TYPE c[4] = {
            SCALAPACK_PHEMM_VALUE(0.25, 0.5),
            SCALAPACK_PHEMM_VALUE(-0.75, 1.25),
            SCALAPACK_PHEMM_VALUE(2.0, -1.0),
            SCALAPACK_PHEMM_VALUE(-1.5, 0.25),
        };
        SCALAPACK_PHEMM_TYPE expected[4];

        memcpy(expected, c, sizeof(c));

        SCALAPACK_PHEMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        phemm_assert_matrix_close(c, expected, 2, 2, 2, SCALAPACK_PHEMM_LABEL " quick return");
    }
}

int main(void) {
    reset_test_stats();
    test_left_upper_ignores_offsets_and_uses_m_sized_lda();
    test_right_lower_uses_n_sized_lda_and_m_sized_ldb_ldc();
    test_alpha_zero_reduces_to_beta_scaling();
    test_zero_rows_quick_return_leaves_matrix_unchanged();
    print_test_summary(SCALAPACK_PHEMM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
