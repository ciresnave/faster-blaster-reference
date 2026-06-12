/* Stronger coverage for dgemmt */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <string.h>

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static double gemmt_entry_d(const double *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemmt_d(char uplo, char transa, char transb, int n, int k, double alpha, const double *a, int lda,
                             const double *b, int ldb, double beta, const double *c_in, int ldc, double *expected) {
    const int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        const int row_start = upper ? 0 : col;
        const int row_end = upper ? (col + 1) : n;

        for (int row = row_start; row < row_end; ++row) {
            const int index = matrix_index(ldc, row, col);
            double value = (beta == 0.0) ? 0.0 : (beta * c_in[index]);

            if (alpha != 0.0 && k > 0) {
                double sum = 0.0;

                for (int depth = 0; depth < k; ++depth) {
                    sum += gemmt_entry_d(a, lda, transa, row, depth) * gemmt_entry_d(b, ldb, transb, depth, col);
                }

                value += alpha * sum;
            }

            expected[index] = value;
        }
    }
}

static void test_dgemmt_n_zero_quick_return(void) {
    TEST_SUITE("DGEMMT basic");
    TEST_CASE("dgemmt: n=0 quick return leaves output unchanged");
    {
        double a[4] = {NAN, -INFINITY, DBL_TRUE_MIN, -0.0};
        double b[4] = {INFINITY, NAN, -DBL_TRUE_MIN, 0.0};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dgemmt('U', 'N', 'N', 0, 2, 1.25, a, 2, b, 2, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "n zero");
    }
}

static void test_dgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("dgemmt: invalid ldc leaves output unchanged");
    {
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double b[4] = {0.25, 1.0, -1.5, 2.0};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        dgemmt('U', 'N', 'N', 2, 2, 1.25, a, 2, b, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_dgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("dgemmt: upper triangle matches formula and preserves NAN guards");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, NAN, INFINITY, DBL_TRUE_MIN};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('U', 'N', 'N', 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2, expected);

        dgemmt('U', 'N', 'N', 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "upper triangle");
    }
}

static void test_dgemmt_lower_triangle_transpose_matches_formula(void) {
    TEST_CASE("dgemmt: lower triangle transpose matches formula and preserves NAN guards");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, INFINITY, NAN, -INFINITY};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('L', 'T', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);

        dgemmt('L', 'T', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "lower transpose");
    }
}

static void test_dgemmt_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("dgemmt: real conjugate-transpose alias matches transpose formula");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, INFINITY, NAN, -INFINITY};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('L', 'C', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);

        dgemmt('L', 'C', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "lower conjugate alias");
    }
}

static void test_dgemmt_embedded_upper_triangle_matches_formula(void) {
    TEST_CASE("dgemmt: embedded upper triangle with padded leading dimensions matches formula");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        double a_storage[8] = {NAN, 1.0, -1.5, -0.0, 0.25, 2.5, INFINITY, -DBL_TRUE_MIN};
        double b_storage[8] = {-INFINITY, -0.25, 0.75, NAN, 2.0, 1.0, DBL_TRUE_MIN, -0.0};
        double c_storage[10] = {INFINITY, -0.0,         -INFINITY, DBL_TRUE_MIN, -DBL_TRUE_MIN,
                                2.0,      DBL_TRUE_MIN, NAN,       -0.0,         INFINITY};
        double expected[10];
        double a_expected[8];
        double b_expected[8];

        memcpy(expected, c_storage, sizeof(c_storage));
        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        expected_gemmt_d('U', 'N', 'N', n, k, 1.25, &a_storage[1], lda, &b_storage[1], ldb, -0.5, &c_storage[1], ldc,
                         &expected[1]);

        dgemmt('U', 'N', 'N', n, k, 1.25, &a_storage[1], lda, &b_storage[1], ldb, -0.5, &c_storage[1], ldc);

        ASSERT_TRUE(compare_double_array_ieee(a_storage, a_expected, 8, 0.0), "A guards");
        ASSERT_TRUE(compare_double_array_ieee(b_storage, b_expected, 8, 0.0), "B guards");
        ASSERT_TRUE(compare_double_array_ieee(c_storage, expected, 10, 1.0e-12), "embedded upper");
    }
}

int main(void) {
    srand(42);
    test_dgemmt_n_zero_quick_return();
    test_dgemmt_invalid_ldc_leaves_output_unchanged();
    test_dgemmt_upper_triangle_preserves_nan_guards();
    test_dgemmt_lower_triangle_transpose_matches_formula();
    test_dgemmt_conjugate_transpose_alias_matches_formula();
    test_dgemmt_embedded_upper_triangle_matches_formula();
    print_test_summary("dgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
