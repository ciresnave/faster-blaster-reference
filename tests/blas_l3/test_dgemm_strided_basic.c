#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static int matrix_index(int layout, int ld, int row, int col) {
    return (layout == CBLAS_ROW_MAJOR) ? ((row * ld) + col) : (row + (col * ld));
}

static double gemm_entry_d(const double *matrix, int layout, int ld, int trans, int row, int col) {
    if (trans == CBLAS_NO_TRANS) {
        return matrix[matrix_index(layout, ld, row, col)];
    }

    if (layout == CBLAS_ROW_MAJOR) {
        return matrix[(col * ld) + row];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_batch_d(int layout, int trans_a, int trans_b, int m, int n, int k, double alpha,
                                  const double *a, int lda, const double *b, int ldb, double beta, const double *c_in,
                                  int ldc, double *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            double sum = 0.0;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_d(a, layout, lda, trans_a, row, index) *
                       gemm_entry_d(b, layout, ldb, trans_b, index, col);
            }

            expected[matrix_index(layout, ldc, row, col)] =
                (alpha * sum) + (beta * c_in[matrix_index(layout, ldc, row, col)]);
        }
    }
}

static void assert_matrix_close_d(const double *actual, const double *expected, int layout, int ldc, int m, int n,
                                  double tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[matrix_index(layout, ldc, row, col)], expected[matrix_index(layout, ldc, row, col)],
                          tol, label);
        }
    }
}

static void test_dgemm_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("DGEMM_STRIDED basic");
    TEST_CASE("dgemm_strided: batch_count=0 quick return leaves output unchanged");
    {
        double a[4] = {NAN, -INFINITY, DBL_TRUE_MIN, -0.0};
        double b[4] = {INFINITY, NAN, -DBL_TRUE_MIN, 0.0};
        double c[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};
        double expected[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};

        dgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 1.25, a, 2, 4LL, b, 2, 4LL, -0.5, c, 2,
                      4LL, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 8, 0.0), "batch_count zero");
    }
}

static void test_dgemm_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("dgemm_strided: alpha zero scales each batch without requiring A or B");
    {
        double c[8] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN, -INFINITY, 0.0, -DBL_TRUE_MIN, NAN};
        double expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5;
        }

        dgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 3, 0.0, NULL, 0, 0LL, NULL, 0, 0LL, -0.5,
                      c, 2, 4LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 8, 0.0), "alpha zero null inputs");
    }
}

static void test_dgemm_strided_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("dgemm_strided: k=0 scales each batch without requiring A or B");
    {
        double c[12] = {0.5, -1.0, 1.5, 2.0, NAN, NAN, -0.25, 0.75, -1.5, 0.5, NAN, NAN};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25, NULL, 0, NULL, 0, -0.5, c,
                              2, expected);
        expected_gemm_batch_d(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25, NULL, 0, NULL, 0, -0.5,
                              c + 6, 2, expected + 6);

        dgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25, NULL, 0, 0LL, NULL, 0, 0LL, -0.5,
                      c, 2, 6LL, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 12, 0.0), "k zero full buffer");
    }
}

static void test_dgemm_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("dgemm_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        double a[12] = {1.0, -2.0, 0.5, 3.0, NAN, NAN, 2.0, 1.5, -1.0, 0.25, NAN, NAN};
        double b[12] = {0.25, 1.0, -1.5, 2.0, NAN, NAN, -2.0, 0.75, 1.25, -0.5, NAN, NAN};
        double c[12] = {0.5, -1.0, 1.5, 2.0, NAN, NAN, -0.25, 0.75, -1.5, 0.5, NAN, NAN};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75, a, 2, b, 2, -0.5, c, 2,
                              expected);
        expected_gemm_batch_d(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75, a + 6, 2, b + 6, 2, -0.5,
                              c + 6, 2, expected + 6);

        dgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75, a, 2, 6LL, b, 2, 6LL, -0.5, c, 2,
                      6LL, 2);

        ASSERT_TRUE(compare_double_array_ieee(c, expected, 12, 1.0e-12), "non-unit stride full buffer");
    }
}

static void test_dgemm_strided_row_major_transpose_matches_formula(void) {
    TEST_CASE("dgemm_strided: row-major transpose batches match explicit formula");
    {
        double a[8] = {1.0, -2.0, 0.5, 3.0, -1.0, 1.25, 2.0, -0.75};
        double b[12] = {0.25, -1.5, 2.0, 1.0, 0.5, -0.25, -2.0, 0.75, 1.25, 1.5, -0.5, 2.0};
        double c[12] = {0.5, -1.0, 1.5, 2.0, -0.25, 0.75, -1.5, 0.5, 0.25, -2.0, 1.0, -0.5};
        double expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_d(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25, a, 2, b, 3, -0.25, c, 3,
                              expected);
        expected_gemm_batch_d(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25, a + 4, 2, b + 6, 3, -0.25,
                              c + 6, 3, expected + 6);

        dgemm_strided(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25, a, 2, 4LL, b, 3, 6LL, -0.25, c, 3,
                      6LL, 2);

        assert_matrix_close_d(c, expected, CBLAS_ROW_MAJOR, 3, 2, 3, 1.0e-12, "row-major transpose batch0");
        assert_matrix_close_d(c + 6, expected + 6, CBLAS_ROW_MAJOR, 3, 2, 3, 1.0e-12, "row-major transpose batch1");
    }
}

int main(void) {
    srand(42);
    test_dgemm_strided_batch_count_zero_quick_return();
    test_dgemm_strided_alpha_zero_scales_c_without_input_batches();
    test_dgemm_strided_k_zero_scales_c_without_input_batches();
    test_dgemm_strided_non_unit_stride_matches_formula();
    test_dgemm_strided_row_major_transpose_matches_formula();
    print_test_summary("dgemm_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
