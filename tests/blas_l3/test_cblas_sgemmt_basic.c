/* Stronger coverage for cblas_sgemmt */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <string.h>

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float gemmt_entry_f(const float *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemmt_f(char uplo, char transa, char transb, int n, int k, float alpha, const float *a, int lda,
                             const float *b, int ldb, float beta, const float *c_in, int ldc, float *expected) {
    const int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        const int row_start = upper ? 0 : col;
        const int row_end = upper ? (col + 1) : n;

        for (int row = row_start; row < row_end; ++row) {
            const int index = matrix_index(ldc, row, col);
            float value = (beta == 0.0F) ? 0.0F : (beta * c_in[index]);

            if (alpha != 0.0F && k > 0) {
                float sum = 0.0F;

                for (int depth = 0; depth < k; ++depth) {
                    sum += gemmt_entry_f(a, lda, transa, row, depth) * gemmt_entry_f(b, ldb, transb, depth, col);
                }

                value += alpha * sum;
            }

            expected[index] = value;
        }
    }
}

static void test_cblas_sgemmt_n_zero_quick_return(void) {
    TEST_SUITE("CBLAS_SGEMMT basic");
    TEST_CASE("cblas_sgemmt: n=0 quick return leaves output unchanged");
    {
        float a[4] = {NAN, -INFINITY, FLT_TRUE_MIN, -0.0F};
        float b[4] = {INFINITY, NAN, -FLT_TRUE_MIN, 0.0F};
        float c[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};

        cblas_sgemmt('U', 'N', 'N', 0, 2, 1.25F, a, 2, b, 2, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "n zero");
    }
}

static void test_cblas_sgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("cblas_sgemmt: invalid ldc leaves output unchanged");
    {
        float a[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float b[4] = {0.25F, 1.0F, -1.5F, 2.0F};
        float c[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};

        cblas_sgemmt('U', 'N', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "invalid ldc");
    }
}

static void test_cblas_sgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("cblas_sgemmt: upper triangle matches formula and preserves NAN guards");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, NAN, INFINITY, FLT_TRUE_MIN};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('U', 'N', 'N', 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2, expected);

        cblas_sgemmt('U', 'N', 'N', 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "upper triangle");
    }
}

static void test_cblas_sgemmt_lower_triangle_transpose_matches_formula(void) {
    TEST_CASE("cblas_sgemmt: lower triangle transpose matches formula and preserves NAN guards");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, INFINITY, NAN, -INFINITY};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('L', 'T', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);

        cblas_sgemmt('L', 'T', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "lower transpose");
    }
}

static void test_cblas_sgemmt_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("cblas_sgemmt: real conjugate-transpose alias matches transpose formula");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, INFINITY, NAN, -INFINITY};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('L', 'C', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);

        cblas_sgemmt('L', 'C', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "lower conjugate alias");
    }
}

int main(void) {
    srand(42);
    test_cblas_sgemmt_n_zero_quick_return();
    test_cblas_sgemmt_invalid_ldc_leaves_output_unchanged();
    test_cblas_sgemmt_upper_triangle_preserves_nan_guards();
    test_cblas_sgemmt_lower_triangle_transpose_matches_formula();
    test_cblas_sgemmt_conjugate_transpose_alias_matches_formula();
    print_test_summary("cblas_sgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
