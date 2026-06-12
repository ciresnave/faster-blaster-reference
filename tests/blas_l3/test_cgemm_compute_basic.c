/* Stronger coverage for cgemm_compute */
#include "../test_common.h"
#include <math.h>
#include <string.h>

extern void cgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float _Complex *a, const int *lda, const float _Complex *b, const int *ldb,
                          const float _Complex *beta, float _Complex *c, const int *ldc);

static float _Complex fc(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float _Complex conjugate_c(float _Complex value) {
    return fc(__real__(value), -__imag__(value));
}

static float _Complex gemm_entry_c(const float _Complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_c(matrix[col + (row * ld)]);
}

static void expected_gemm_compute_c(char transa, char transb, int m, int n, int k, const float _Complex *a, int lda,
                                    const float _Complex *b, int ldb, const float _Complex *beta,
                                    const float _Complex *c_in, int ldc, float _Complex *expected) {
    const float _Complex beta_value = beta ? *beta : fc(0.0F, 0.0F);

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float _Complex value = beta ? (beta_value * c_in[matrix_index(ldc, row, col)]) : fc(0.0F, 0.0F);

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry_c(a, lda, transa, row, depth) * gemm_entry_c(b, ldb, transb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_cgemm_compute_n_zero_quick_return(void) {
    TEST_SUITE("CGEMM_COMPUTE basic");
    TEST_CASE("cgemm_compute: n=0 quick return leaves output unchanged");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const float _Complex beta = fc(-0.5F, 0.25F);
        float _Complex a[4] = {fc(NAN, -INFINITY), fc(INFINITY, NAN), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                               fc(-INFINITY, 0.0F)};
        float _Complex b[4] = {fc(-INFINITY, NAN), fc(NAN, -0.0F), fc(INFINITY, -INFINITY),
                               fc(-FLT_TRUE_MIN, FLT_TRUE_MIN)};
        float _Complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                               fc(-INFINITY, NAN)};
        float _Complex expected[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                      fc(-INFINITY, NAN)};

        cgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 0.0F), "n zero");
    }
}

static void test_cgemm_compute_null_beta_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cgemm_compute: null beta defaults to zero and conjugate-transpose matches formula");
    {
        const char transa = 'C';
        const char transb = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        float _Complex a[4] = {fc(1.0F, 2.0F), fc(-2.0F, 0.5F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float _Complex b[4] = {fc(0.25F, -1.5F), fc(2.0F, 0.5F), fc(1.0F, -0.25F), fc(-0.5F, 1.0F)};
        float _Complex c[4] = {fc(NAN, NAN), fc(NAN, NAN), fc(NAN, NAN), fc(NAN, NAN)};
        float _Complex expected[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};

        expected_gemm_compute_c(transa, transb, m, n, k, a, lda, b, ldb, NULL, c, ldc, expected);
        cgemm_compute(&transa, &transb, &m, &n, &k, a, &lda, b, &ldb, NULL, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 1.0e-5F), "null beta conjugate");
    }
}

static void test_cgemm_compute_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE("cgemm_compute: padded ldc preserves NAN guards");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        const float _Complex beta = fc(-0.25F, 0.5F);
        float _Complex a[4] = {fc(1.0F, 0.5F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float _Complex b[4] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F)};
        float _Complex c[6] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),   fc(NAN, -INFINITY),
                               fc(2.0F, -0.5F), fc(-0.25F, 0.75F), fc(INFINITY, NAN)};
        float _Complex expected[6];
        float _Complex a_expected[4];
        float _Complex b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute_c(trans, trans, m, n, k, a, lda, b, ldb, &beta, c, ldc, expected);
        cgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, a_expected, 4, 0.0F), "A unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, b_expected, 4, 0.0F), "B unchanged");
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 6, 1.0e-5F), "padded ldc");
    }
}

int main(void) {
    srand(42);
    test_cgemm_compute_n_zero_quick_return();
    test_cgemm_compute_null_beta_conjugate_transpose_matches_formula();
    test_cgemm_compute_padded_ldc_preserves_nan_guards();
    print_test_summary("cgemm_compute");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
