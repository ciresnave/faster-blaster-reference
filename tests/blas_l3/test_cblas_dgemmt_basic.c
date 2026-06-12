/* Stronger coverage for cblas_dgemmt */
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

static void test_cblas_dgemmt_n_zero_quick_return(void) {
    TEST_SUITE("CBLAS_DGEMMT basic");
    TEST_CASE("cblas_dgemmt: n=0 quick return leaves output unchanged");
    {
        double a[4] = {NAN, -INFINITY, DBL_TRUE_MIN, -0.0};
        double b[4] = {INFINITY, NAN, -DBL_TRUE_MIN, 0.0};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        cblas_dgemmt('U', 'N', 'N', 0, 2, 1.25, a, 2, b, 2, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "n zero");
    }
}

static void test_cblas_dgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("cblas_dgemmt: invalid ldc leaves output unchanged");
    {
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double b[4] = {0.25, 1.0, -1.5, 2.0};
        double c[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        cblas_dgemmt('U', 'N', 'N', 2, 2, 1.25, a, 2, b, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_cblas_dgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("cblas_dgemmt: upper triangle matches formula and preserves NAN guards");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, NAN, INFINITY, DBL_TRUE_MIN};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('U', 'N', 'N', 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2, expected);

        cblas_dgemmt('U', 'N', 'N', 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "upper triangle");
    }
}

static void test_cblas_dgemmt_lower_triangle_transpose_matches_formula(void) {
    TEST_CASE("cblas_dgemmt: lower triangle transpose matches formula and preserves NAN guards");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, INFINITY, NAN, -INFINITY};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('L', 'T', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);

        cblas_dgemmt('L', 'T', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "lower transpose");
    }
}

static void test_cblas_dgemmt_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("cblas_dgemmt: real conjugate-transpose alias matches transpose formula");
    {
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[4] = {-0.0, INFINITY, NAN, -INFINITY};
        double expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_d('L', 'C', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);

        cblas_dgemmt('L', 'C', 'N', 2, 2, 1.25, a, 2, b, 2, -0.25, c, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 1.0e-12), "lower conjugate alias");
    }
}

int main(void) {
    srand(42);
    test_cblas_dgemmt_n_zero_quick_return();
    test_cblas_dgemmt_invalid_ldc_leaves_output_unchanged();
    test_cblas_dgemmt_upper_triangle_preserves_nan_guards();
    test_cblas_dgemmt_lower_triangle_transpose_matches_formula();
    test_cblas_dgemmt_conjugate_transpose_alias_matches_formula();
    print_test_summary("cblas_dgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
