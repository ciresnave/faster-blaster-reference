/* Stronger coverage for cblas_dgemm3m_batch_strided */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

enum { CBLAS_ORDER_IGNORED = 101 };

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static double gemm_entry_d(const double *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_batch_d(char trans_a, char trans_b, int m, int n, int k, double alpha, const double *a,
                                  int lda, const double *b, int ldb, double beta, const double *c_in, int ldc,
                                  double *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            double sum = 0.0;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_d(a, lda, trans_a, row, index) * gemm_entry_d(b, ldb, trans_b, index, col);
            }

            expected[matrix_index(ldc, row, col)] = (alpha * sum) + (beta * c_in[matrix_index(ldc, row, col)]);
        }
    }
}

static void test_cblas_dgemm3m_batch_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("CBLAS_DGEMM3M_BATCH_STRIDED basic");
    TEST_CASE("cblas_dgemm3m_batch_strided: batch_count=0 quick return leaves output unchanged");
    {
        double a[4] = {NAN, -INFINITY, DBL_TRUE_MIN, -0.0};
        double b[4] = {INFINITY, NAN, -DBL_TRUE_MIN, 0.0};
        double c[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};
        double expected[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};

        cblas_dgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, 1.25, a, 2, 4LL, b, 2, 4LL, -0.5, c, 2, 4LL,
                                    0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 8, 0.0), "batch_count zero");
    }
}

static void test_cblas_dgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cblas_dgemm3m_batch_strided: alpha zero scales each batch without requiring A or B");
    {
        double c[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};
        double expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5;
        }

        cblas_dgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 3, 0.0, NULL, 2, 0LL, NULL, 3, 0LL, -0.5, c, 2,
                                    4LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 8, 0.0), "alpha zero null inputs");
    }
}

static void test_cblas_dgemm3m_batch_strided_k_zero_scales_output_by_beta(void) {
    TEST_CASE("cblas_dgemm3m_batch_strided: k=0 scales each batch by beta and preserves guards");
    {
        double a[2] = {1.0, -2.0};
        double b[2] = {0.25, 1.0};
        double c[12] = {NAN,           -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0,
                        -DBL_TRUE_MIN, NAN,  0.0,      -0.0,         INFINITY,  DBL_TRUE_MIN};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 4; ++index) {
            expected[index] *= -0.5;
            expected[6 + index] *= -0.5;
        }

        cblas_dgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 0, 1.25, a, 2, 1LL, b, 2, 1LL, -0.5, c, 2, 6LL,
                                    2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 12, 1.0e-12), "k zero beta scale");
    }
}

static void test_cblas_dgemm3m_batch_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("cblas_dgemm3m_batch_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        double a[12] = {1.0, -2.0, 0.5, 3.0, NAN, -INFINITY, 2.0, 1.5, -1.0, 0.25, INFINITY, -0.0};
        double b[12] = {0.25, 1.0, -1.5, 2.0, INFINITY, NAN, -2.0, 0.75, 1.25, -0.5, -DBL_TRUE_MIN, 0.0};
        double c[12] = {0.5, -1.0, 1.5, 2.0, NAN, -INFINITY, -0.25, 0.75, -1.5, 0.5, INFINITY, DBL_TRUE_MIN};
        double expected[12];
        double a_expected[12];
        double b_expected[12];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_batch_d('N', 'N', 2, 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2, expected);
        expected_gemm_batch_d('N', 'N', 2, 2, 2, 0.75, a + 6, 2, b + 6, 2, -0.5, c + 6, 2, expected + 6);

        cblas_dgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, 0.75, a, 2, 6LL, b, 2, 6LL, -0.5, c, 2, 6LL,
                                    2);

        ASSERT_TRUE(compare_double_array_ieee(a, a_expected, 12, 0.0), "A guards");
        ASSERT_TRUE(compare_double_array_ieee(b, b_expected, 12, 0.0), "B guards");
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 12, 1.0e-12), "non-unit stride batches");
    }
}

static void test_cblas_dgemm3m_batch_strided_transpose_matches_formula(void) {
    TEST_CASE("cblas_dgemm3m_batch_strided: transpose batches match explicit formula");
    {
        double a[8] = {1.0, -2.0, 0.5, 3.0, -1.0, 1.25, 2.0, -0.75};
        double b[12] = {0.25, -1.5, 1.0, 0.5, -2.0, 0.75, 2.0, -0.25, 1.25, 1.5, -0.5, 2.0};
        double c[12] = {0.5, -1.0, 1.5, 2.0, -0.25, 0.75, -1.5, 0.5, 0.25, -2.0, 1.0, -0.5};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d('T', 'N', 2, 3, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);
        expected_gemm_batch_d('T', 'N', 2, 3, 2, 1.25, a + 4, 2, b + 6, 2, -0.25, c + 6, 2, expected + 6);

        cblas_dgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'T', 'N', 2, 3, 2, 1.25, a, 2, 4LL, b, 2, 6LL, -0.25, c, 2,
                                    6LL, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 12, 1.0e-12), "transpose batches");
    }
}

int main(void) {
    srand(42);
    test_cblas_dgemm3m_batch_strided_batch_count_zero_quick_return();
    test_cblas_dgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches();
    test_cblas_dgemm3m_batch_strided_k_zero_scales_output_by_beta();
    test_cblas_dgemm3m_batch_strided_non_unit_stride_matches_formula();
    test_cblas_dgemm3m_batch_strided_transpose_matches_formula();
    print_test_summary("cblas_dgemm3m_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
