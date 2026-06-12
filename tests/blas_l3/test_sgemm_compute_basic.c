/* Stronger coverage for sgemm_compute */
#include "../test_common.h"
#include <math.h>
#include <string.h>

extern void sgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float *a, const int *lda, const float *b, const int *ldb, const float *beta, float *c,
                          const int *ldc);

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float gemm_entry_f(const float *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_compute_f(char transa, char transb, int m, int n, int k, const float *a, int lda,
                                    const float *b, int ldb, const float *beta, const float *c_in, int ldc,
                                    float *expected) {
    const float beta_value = beta ? *beta : 0.0F;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float value = beta ? (beta_value * c_in[matrix_index(ldc, row, col)]) : 0.0F;

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry_f(a, lda, transa, row, depth) * gemm_entry_f(b, ldb, transb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_sgemm_compute_n_zero_quick_return(void) {
    TEST_SUITE("SGEMM_COMPUTE basic");
    TEST_CASE("sgemm_compute: n=0 quick return leaves output unchanged");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const float beta = -0.5F;
        float a[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float b[4] = {0.25F, 1.0F, -1.5F, 2.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        sgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "n zero");
    }
}

static void test_sgemm_compute_null_beta_transpose_matches_formula(void) {
    TEST_CASE("sgemm_compute: null beta defaults to zero and transpose matches formula");
    {
        const char transa = 'T';
        const char transb = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[4] = {NAN, NAN, NAN, NAN};
        float expected[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        expected_gemm_compute_f(transa, transb, m, n, k, a, lda, b, ldb, NULL, c, ldc, expected);
        sgemm_compute(&transa, &transb, &m, &n, &k, a, &lda, b, &ldb, NULL, c, &ldc);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 1.0e-5F), "null beta transpose");
    }
}

static void test_sgemm_compute_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE("sgemm_compute: padded ldc preserves NAN guards");
    {
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        const float beta = 0.25F;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[6] = {0.5F, -1.0F, NAN, 1.5F, -2.0F, -INFINITY};
        float expected[6];
        float a_expected[4];
        float b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute_f(trans, trans, m, n, k, a, lda, b, ldb, &beta, c, ldc, expected);
        sgemm_compute(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(compare_float_array_ieee(a, a_expected, 4, 0.0F), "A unchanged");
        ASSERT_TRUE(compare_float_array_ieee(b, b_expected, 4, 0.0F), "B unchanged");
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 6, 1.0e-5F), "padded ldc");
    }
}

int main(void) {
    srand(42);
    test_sgemm_compute_n_zero_quick_return();
    test_sgemm_compute_null_beta_transpose_matches_formula();
    test_sgemm_compute_padded_ldc_preserves_nan_guards();
    print_test_summary("sgemm_compute");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
