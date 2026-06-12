/* Stronger coverage for sgemmt */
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

static void test_sgemmt_n_zero_quick_return(void) {
    TEST_SUITE("SGEMMT basic");
    TEST_CASE("sgemmt: n=0 quick return leaves output unchanged");
    {
        float a[4] = {NAN, -INFINITY, FLT_TRUE_MIN, -0.0F};
        float b[4] = {INFINITY, NAN, -FLT_TRUE_MIN, 0.0F};
        float c[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};

        sgemmt('U', 'N', 'N', 0, 2, 1.25F, a, 2, b, 2, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "n zero");
    }
}

static void test_sgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("sgemmt: invalid ldc leaves output unchanged");
    {
        float a[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float b[4] = {0.25F, 1.0F, -1.5F, 2.0F};
        float c[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};

        sgemmt('U', 'N', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "invalid ldc");
    }
}

static void test_sgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("sgemmt: upper triangle matches formula and preserves NAN guards");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, NAN, INFINITY, FLT_TRUE_MIN};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('U', 'N', 'N', 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2, expected);

        sgemmt('U', 'N', 'N', 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "upper triangle");
    }
}

static void test_sgemmt_lower_triangle_transpose_matches_formula(void) {
    TEST_CASE("sgemmt: lower triangle transpose matches formula and preserves NAN guards");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, INFINITY, NAN, -INFINITY};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('L', 'T', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);

        sgemmt('L', 'T', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "lower transpose");
    }
}

static void test_sgemmt_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("sgemmt: real conjugate-transpose alias matches transpose formula");
    {
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {-0.0F, INFINITY, NAN, -INFINITY};
        float expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_f('L', 'C', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);

        sgemmt('L', 'C', 'N', 2, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "lower conjugate alias");
    }
}

static void test_sgemmt_embedded_upper_triangle_matches_formula(void) {
    TEST_CASE("sgemmt: embedded upper triangle with padded leading dimensions matches formula");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        float a_storage[8] = {NAN, 1.0F, -1.5F, -0.0F, 0.25F, 2.5F, INFINITY, -FLT_TRUE_MIN};
        float b_storage[8] = {-INFINITY, -0.25F, 0.75F, NAN, 2.0F, 1.0F, FLT_TRUE_MIN, -0.0F};
        float c_storage[10] = {INFINITY, -0.0F,        -INFINITY, FLT_TRUE_MIN, -FLT_TRUE_MIN,
                               2.0F,     FLT_TRUE_MIN, NAN,       -0.0F,        INFINITY};
        float expected[10];
        float a_expected[8];
        float b_expected[8];

        memcpy(expected, c_storage, sizeof(c_storage));
        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        expected_gemmt_f('U', 'N', 'N', n, k, 1.25F, &a_storage[1], lda, &b_storage[1], ldb, -0.5F, &c_storage[1], ldc,
                         &expected[1]);

        sgemmt('U', 'N', 'N', n, k, 1.25F, &a_storage[1], lda, &b_storage[1], ldb, -0.5F, &c_storage[1], ldc);

        ASSERT_TRUE(compare_float_array_ieee(a_storage, a_expected, 8, 0.0F), "A guards");
        ASSERT_TRUE(compare_float_array_ieee(b_storage, b_expected, 8, 0.0F), "B guards");
        ASSERT_TRUE(compare_float_array_ieee(c_storage, expected, 10, 1.0e-5F), "embedded upper");
    }
}

int main(void) {
    srand(42);
    test_sgemmt_n_zero_quick_return();
    test_sgemmt_invalid_ldc_leaves_output_unchanged();
    test_sgemmt_upper_triangle_preserves_nan_guards();
    test_sgemmt_lower_triangle_transpose_matches_formula();
    test_sgemmt_conjugate_transpose_alias_matches_formula();
    test_sgemmt_embedded_upper_triangle_matches_formula();
    print_test_summary("sgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
