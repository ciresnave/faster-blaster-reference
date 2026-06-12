/* Stronger coverage for dgemm_batch */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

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

static void assert_matrix_close_d(const double *actual, const double *expected, int ldc, int m, int n, double tol,
                                  const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[matrix_index(ldc, row, col)], expected[matrix_index(ldc, row, col)], tol, label);
        }
    }
}

static void assert_buffer_unchanged_d(const double *actual, const double *expected, int length, double tol,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, label);
    }
}

static void test_dgemm_batch_count_zero_quick_return(void) {
    TEST_SUITE("DGEMM_BATCH basic");
    TEST_CASE("dgemm_batch: batch_count=0 quick return leaves output unchanged");
    {
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double b[4] = {0.25, 1.0, -1.5, 2.0};
        double c[8] = {0.5, -1.0, 1.5, 2.0, -0.25, 0.75, -1.5, 0.5};
        double expected[8];

        memcpy(expected, c, sizeof(c));
        dgemm_batch('N', 'N', 2, 2, 2, 1.25, a, 2, b, 2, -0.5, c, 2, 0);
        assert_buffer_unchanged_d(c, expected, 8, 0.0, "batch_count zero");
    }
}

static void test_dgemm_batch_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("dgemm_batch: alpha zero scales each batch without requiring A or B");
    {
        double c[8] = {0.5, -1.0, 1.5, 2.0, -0.25, 0.75, -1.5, 0.5};
        double expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5;
        }

        dgemm_batch('N', 'N', 2, 2, 3, 0.0, NULL, 2, NULL, 3, -0.5, c, 2, 2);
        assert_buffer_unchanged_d(c, expected, 8, 1.0e-12, "alpha zero null inputs");
    }
}

static void test_dgemm_batch_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("dgemm_batch: k=0 scales each batch without requiring A or B");
    {
        double c[12] = {0.5, -1.0, NAN, 1.5, 2.0, NAN, -0.25, 0.75, NAN, -1.5, 0.5, NAN};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d('N', 'N', 2, 2, 0, 1.25, NULL, 0, NULL, 0, -0.5, c, 3, expected);
        expected_gemm_batch_d('N', 'N', 2, 2, 0, 1.25, NULL, 0, NULL, 0, -0.5, c + 6, 3, expected + 6);

        dgemm_batch('N', 'N', 2, 2, 0, 1.25, NULL, 0, NULL, 0, -0.5, c, 3, 2);

        assert_matrix_close_d(c, expected, 3, 2, 2, 1.0e-12, "k zero batch0");
        assert_matrix_close_d(c + 6, expected + 6, 3, 2, 2, 1.0e-12, "k zero batch1");
        ASSERT_TRUE(isnan(c[2]), "k zero batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[5]), "k zero batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(c[8]), "k zero batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[11]), "k zero batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_dgemm_batch_padded_batches_match_formula(void) {
    TEST_CASE("dgemm_batch: padded batches match explicit formula and preserve NAN guards");
    {
        double a[12] = {1.0, -2.0, NAN, 0.5, 3.0, NAN, 2.0, 1.5, NAN, -1.0, 0.25, NAN};
        double b[12] = {0.25, -1.5, NAN, 1.0, 0.5, NAN, -2.0, 1.25, NAN, 0.75, -0.5, NAN};
        double c[12] = {0.5, -1.0, NAN, 1.5, 2.0, NAN, -0.25, 0.75, NAN, -1.5, 0.5, NAN};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d('N', 'N', 2, 2, 2, 0.75, a, 3, b, 3, -0.5, c, 3, expected);
        expected_gemm_batch_d('N', 'N', 2, 2, 2, 0.75, a + 6, 3, b + 6, 3, -0.5, c + 6, 3, expected + 6);

        dgemm_batch('N', 'N', 2, 2, 2, 0.75, a, 3, b, 3, -0.5, c, 3, 2);

        assert_matrix_close_d(c, expected, 3, 2, 2, 1.0e-12, "padded batch0");
        assert_matrix_close_d(c + 6, expected + 6, 3, 2, 2, 1.0e-12, "padded batch1");
        ASSERT_TRUE(isnan(c[2]), "batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[5]), "batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(c[8]), "batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[11]), "batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_dgemm_batch_transpose_matches_formula(void) {
    TEST_CASE("dgemm_batch: transpose batches match explicit formula");
    {
        double a[8] = {1.0, -2.0, 0.5, 3.0, -1.0, 1.25, 2.0, -0.75};
        double b[12] = {0.25, -1.5, 1.0, 0.5, -2.0, 0.75, 2.0, -0.25, 1.25, 1.5, -0.5, 2.0};
        double c[12] = {0.5, -1.0, 1.5, 2.0, -0.25, 0.75, -1.5, 0.5, 0.25, -2.0, 1.0, -0.5};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d('T', 'N', 2, 3, 2, 1.25, a, 2, b, 2, -0.25, c, 2, expected);
        expected_gemm_batch_d('T', 'N', 2, 3, 2, 1.25, a + 4, 2, b + 6, 2, -0.25, c + 6, 2, expected + 6);

        dgemm_batch('T', 'N', 2, 3, 2, 1.25, a, 2, b, 2, -0.25, c, 2, 2);

        assert_matrix_close_d(c, expected, 2, 2, 3, 1.0e-12, "transpose batch0");
        assert_matrix_close_d(c + 6, expected + 6, 2, 2, 3, 1.0e-12, "transpose batch1");
    }
}

int main(void) {
    srand(42);
    test_dgemm_batch_count_zero_quick_return();
    test_dgemm_batch_alpha_zero_scales_c_without_input_batches();
    test_dgemm_batch_k_zero_scales_c_without_input_batches();
    test_dgemm_batch_padded_batches_match_formula();
    test_dgemm_batch_transpose_matches_formula();
    print_test_summary("dgemm_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
