#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static float gemm_entry_f(const float *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_f(char trans_a, char trans_b, int m, int n, int k, float alpha, const float *a, int lda,
                            const float *b, int ldb, float beta, const float *c_in, int ldc, float *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, lda, trans_a, row, index) * gemm_entry_f(b, ldb, trans_b, index, col);
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_matrix_close_f(const float *actual, const float *expected, int m, int n, int ldc, float tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ldc)], expected[row + (col * m)], tol, label);
        }
    }
}

static void assert_row_major_matches_col_major_f(const float *row_major, const float *col_major, int m, int n,
                                                 int row_ld, int col_ld, float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(row_major[(row * row_ld) + col], col_major[col + (row * col_ld)], tol, label);
        }
    }
}

static void test_sgemm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("SGEMM basic");
    TEST_CASE("cblas_sgemm: alpha zero still scales C by beta");
    {
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, -1.0F, 0.5F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[6] = {1.0F, 0.5F, -1.5F, 2.0F, -0.75F, 3.0F};
        float expected[6];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = -0.5F * c[idx];
        }

        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.0F, a, 3, b, 2, -0.5F, c, 3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-6F, "alpha zero beta scale");
    }
}

static void test_sgemm_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_sgemm: no-transpose path matches explicit matrix product");
    {
        float a[6] = {1.0F, -1.5F, 0.25F, 2.5F, -0.5F, 1.25F};
        float b[4] = {-0.25F, 0.75F, 2.0F, 1.0F};
        float c[6] = {0.5F, 1.0F, -2.0F, 0.75F, -1.0F, 2.0F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('N', 'N', 3, 2, 2, 1.25F, a, 3, b, 2, -0.5F, c_in, 3, expected);
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 1.25F, a, 3, b, 2, -0.5F, c, 3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-5F, "no-trans explicit");
    }
}

static void test_sgemm_transpose_paths_match_formula(void) {
    TEST_CASE("cblas_sgemm: transpose paths match explicit formula");
    {
        float a[4] = {1.0F, -1.5F, 0.25F, 2.5F};
        float b[6] = {-0.25F, 0.75F, 2.0F, 1.0F, -1.5F, 0.5F};
        float c[6] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('T', 'T', 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c_in, 2, expected);
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_TRANS, 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c, 2);
        assert_matrix_close_f(c, expected, 2, 3, 2, 1.0e-5F, "transpose explicit");
    }
}

static void test_sgemm_row_major_matches_col_major_transform(void) {
    TEST_CASE("cblas_sgemm: row-major wrapper matches transformed col-major call");
    {
        float a[4] = {1.0F, 0.25F, -2.5F, 3.0F};
        float b[6] = {-1.5F, 2.0F, 0.5F, 1.25F, -0.75F, 3.0F};
        float c_col[6] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F};
        float c_row[6];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.75F, b, 3, a, 2, 0.5F, c_col, 3);
        cblas_sgemm(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c_row, 3);
        assert_row_major_matches_col_major_f(c_row, c_col, 2, 3, 3, 3, 1.0e-5F, "row-major transform");
    }
}

int main(void) {
    srand(42);
    test_sgemm_alpha_zero_scales_c_by_beta();
    test_sgemm_no_trans_matches_explicit_formula();
    test_sgemm_transpose_paths_match_formula();
    test_sgemm_row_major_matches_col_major_transform();
    print_test_summary("sgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

