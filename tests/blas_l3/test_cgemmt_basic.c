/* Stronger coverage for cgemmt */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <string.h>

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float_complex conjugate_c(float_complex value) {
    return fc(crealf(value), -cimagf(value));
}

static int is_zero_c(float_complex value) {
    return crealf(value) == 0.0F && cimagf(value) == 0.0F;
}

static float_complex gemmt_entry_c(const float_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_c(matrix[col + (row * ld)]);
}

static void expected_gemmt_c(char uplo, char transa, char transb, int n, int k, float_complex alpha,
                             const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                             const float_complex *c_in, int ldc, float_complex *expected) {
    const int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        const int row_start = upper ? 0 : col;
        const int row_end = upper ? (col + 1) : n;

        for (int row = row_start; row < row_end; ++row) {
            const int index = matrix_index(ldc, row, col);
            float_complex value = is_zero_c(beta) ? fc(0.0F, 0.0F) : (beta * c_in[index]);

            if (!is_zero_c(alpha) && k > 0) {
                float_complex sum = fc(0.0F, 0.0F);

                for (int depth = 0; depth < k; ++depth) {
                    sum += gemmt_entry_c(a, lda, transa, row, depth) * gemmt_entry_c(b, ldb, transb, depth, col);
                }

                value += alpha * sum;
            }

            expected[index] = value;
        }
    }
}

static void test_cgemmt_n_zero_quick_return(void) {
    TEST_SUITE("CGEMMT basic");
    TEST_CASE("cgemmt: n=0 quick return leaves output unchanged");
    {
        float_complex a[4] = {fc(NAN, -INFINITY), fc(INFINITY, NAN), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, 0.0F)};
        float_complex b[4] = {fc(-INFINITY, NAN), fc(NAN, -0.0F), fc(INFINITY, -INFINITY),
                              fc(-FLT_TRUE_MIN, FLT_TRUE_MIN)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex expected[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cgemmt('U', 'N', 'N', 0, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 0.0F), "n zero");
    }
}

static void test_cgemmt_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE("cgemmt: invalid ldc leaves output unchanged");
    {
        float_complex a[4] = {fc(1.0F, 0.5F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float_complex b[4] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex expected[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cgemmt('U', 'N', 'N', 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 0.0F), "invalid ldc");
    }
}

static void test_cgemmt_upper_triangle_preserves_nan_guards(void) {
    TEST_CASE("cgemmt: upper triangle matches formula and preserves NAN guards");
    {
        float_complex a[4] = {fc(1.0F, 0.5F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float_complex b[4] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F)};
        float_complex c[4] = {fc(-0.0F, 0.0F), fc(NAN, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-FLT_TRUE_MIN, 0.0F)};
        float_complex expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_c('U', 'N', 'N', 2, 2, fc(0.75F, -0.25F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 2, expected);

        cgemmt('U', 'N', 'N', 2, 2, fc(0.75F, -0.25F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 1.0e-5F), "upper triangle");
    }
}

static void test_cgemmt_lower_triangle_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cgemmt: lower triangle conjugate-transpose matches formula and preserves NAN guards");
    {
        float_complex a[4] = {fc(1.0F, 2.0F), fc(-2.0F, 0.5F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float_complex b[4] = {fc(0.25F, -1.5F), fc(2.0F, 0.5F), fc(1.0F, -0.25F), fc(-0.5F, 1.0F)};
        float_complex c[4] = {fc(-0.0F, 0.0F), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN), fc(NAN, -INFINITY),
                              fc(-FLT_TRUE_MIN, 0.0F)};
        float_complex expected[4];

        memcpy(expected, c, sizeof(c));
        expected_gemmt_c('L', 'C', 'N', 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.25F, 0.5F), c, 2, expected);

        cgemmt('L', 'C', 'N', 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.25F, 0.5F), c, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 1.0e-5F), "lower conjugate");
    }
}

static void test_cgemmt_embedded_upper_triangle_matches_formula(void) {
    TEST_CASE("cgemmt: embedded upper triangle with padded leading dimensions matches formula");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        float_complex a_storage[8] = {fc(NAN, -INFINITY),
                                      fc(1.0F, 0.5F),
                                      fc(-2.0F, 1.0F),
                                      fc(INFINITY, -0.0F),
                                      fc(0.5F, -1.5F),
                                      fc(3.0F, 0.25F),
                                      fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                      fc(-0.0F, 0.0F)};
        float_complex b_storage[8] = {fc(-INFINITY, NAN),
                                      fc(0.25F, -0.5F),
                                      fc(1.0F, 1.25F),
                                      fc(NAN, -0.0F),
                                      fc(-1.5F, 0.75F),
                                      fc(2.0F, -0.25F),
                                      fc(FLT_TRUE_MIN, FLT_TRUE_MIN),
                                      fc(-0.0F, -0.0F)};
        float_complex c_storage[10] = {fc(NAN, -INFINITY),
                                       fc(-0.0F, 0.0F),
                                       fc(INFINITY, -INFINITY),
                                       fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                       fc(-FLT_TRUE_MIN, FLT_TRUE_MIN),
                                       fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                       fc(-FLT_TRUE_MIN, 0.0F),
                                       fc(-0.0F, -0.0F),
                                       fc(INFINITY, NAN),
                                       fc(-INFINITY, NAN)};
        float_complex expected[10];
        float_complex a_expected[8];
        float_complex b_expected[8];

        memcpy(expected, c_storage, sizeof(c_storage));
        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        expected_gemmt_c('U', 'N', 'N', n, k, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1], ldb,
                         fc(-0.5F, 0.25F), &c_storage[1], ldc, &expected[1]);

        cgemmt('U', 'N', 'N', n, k, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1], ldb, fc(-0.5F, 0.25F),
               &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_float_array_ieee(a_storage, a_expected, 8, 0.0F), "A guards");
        ASSERT_TRUE(compare_complex_float_array_ieee(b_storage, b_expected, 8, 0.0F), "B guards");
        ASSERT_TRUE(compare_complex_float_array_ieee(c_storage, expected, 10, 1.0e-5F), "embedded upper");
    }
}

int main(void) {
    srand(42);
    test_cgemmt_n_zero_quick_return();
    test_cgemmt_invalid_ldc_leaves_output_unchanged();
    test_cgemmt_upper_triangle_preserves_nan_guards();
    test_cgemmt_lower_triangle_conjugate_transpose_matches_formula();
    test_cgemmt_embedded_upper_triangle_matches_formula();
    print_test_summary("cgemmt");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
