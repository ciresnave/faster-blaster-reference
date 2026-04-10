
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static float syr2k_term1_f(const float *a, int lda, const float *b, int ldb, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static float syr2k_term2_f(const float *a, int lda, const float *b, int ldb, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

static void assert_triangle_close_f(const float *actual, const float *expected, int n, int ldc, char uplo, float tol,
                                    const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ldc)], expected[row + (col * n)], tol, label);
        }
    }
}

static void reconstruct_symmetric_f(const float *stored, int n, int ldc, char uplo, float *full) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if ((uplo == 'U' || uplo == 'u') ? (row <= col) : (row >= col)) {
                full[row + (col * n)] = stored[row + (col * ldc)];
            } else {
                full[row + (col * n)] = stored[col + (row * ldc)];
            }
        }
    }
}

static void expected_syr2k_f(char uplo, char trans, int n, int k, float alpha, const float *a, int lda, const float *b,
                             int ldb, float beta, const float *c_in, int ldc, float *expected) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float sum = 0.0F;

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_f(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_f(a, lda, b, ldb, trans, row, col, index);
            }

            expected[row + (col * n)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_full_matrix_close_f(const float *actual, const float *expected, int n, float tol,
                                       const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * n)], expected[row + (col * n)], tol, label);
        }
    }
}

static void test_ssyr2k_k_zero_scales_triangle_by_beta(void) {
    TEST_SUITE("SSYR2K basic");
    TEST_CASE("cblas_ssyr2k: k=0 still scales stored triangle by beta");
    {
        float a[1] = {123.0F};
        float b[1] = {-42.0F};
        float c[9] = {1.0F, 9.0F, 8.0F, 0.5F, -1.5F, 7.0F, -6.0F, 3.5F, 2.0F};
        float expected[9] = {0};

        expected[0] = 1.0F * -0.5F;
        expected[1 + (1 * 3)] = -1.5F * -0.5F;
        expected[2 + (2 * 3)] = 2.0F * -0.5F;
        expected[0 + (1 * 3)] = 0.5F * -0.5F;
        expected[0 + (2 * 3)] = -6.0F * -0.5F;
        expected[1 + (2 * 3)] = 3.5F * -0.5F;

        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, 2.0F, a, 3, b, 3, -0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'U', 1.0e-6F, "k zero beta scale");
    }
}

static void test_ssyr2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_ssyr2k: upper no-transpose matches explicit symmetric rank-2k update");
    {
        float a[6] = {1.0F, -1.5F, 0.25F, 2.5F, -0.5F, 1.25F};
        float b[6] = {-0.25F, 0.75F, 2.0F, 1.0F, -1.5F, 0.5F};
        float c[9] = {0.5F, 1.0F, -2.0F, 0.75F, -1.0F, 2.0F, 4.0F, 1.25F, -0.25F};
        float c_in[9];
        float expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('U', 'N', 3, 2, 1.25F, a, 3, b, 3, -0.5F, c_in, 3, expected);
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.25F, a, 3, b, 3, -0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'U', 1.0e-5F, "upper no-trans");
    }
}

static void test_ssyr2k_lower_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_ssyr2k: lower transpose matches explicit symmetric rank-2k update");
    {
        float a[6] = {1.0F, 0.25F, -2.5F, 3.0F, -1.0F, 0.75F};
        float b[6] = {-1.5F, 2.0F, 0.5F, 1.25F, -0.75F, 3.0F};
        float c[9] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F, 3.0F, -2.0F, 0.5F};
        float c_in[9];
        float expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('L', 'T', 3, 2, 0.75F, a, 2, b, 2, 0.5F, c_in, 3, expected);
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75F, a, 2, b, 2, 0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'L', 1.0e-5F, "lower trans");
    }
}

static void test_ssyr2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_ssyr2k: upper and lower storage produce the same symmetric matrix");
    {
        float c_seed[9] = {0.5F, 0.75F, 3.0F, 0.75F, -1.0F, 1.5F, 3.0F, 1.5F, -0.25F};
        float c_upper[9];
        float c_lower[9];
        float a[6] = {1.0F, -1.5F, 0.25F, 2.5F, -0.5F, 1.25F};
        float b[6] = {-0.25F, 0.75F, 2.0F, 1.0F, -1.5F, 0.5F};
        float full_upper[9];
        float full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.0F, a, 3, b, 3, 0.5F, c_upper, 3);
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, 1.0F, a, 3, b, 3, 0.5F, c_lower, 3);
        reconstruct_symmetric_f(c_upper, 3, 3, 'U', full_upper);
        reconstruct_symmetric_f(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_f(full_upper, full_lower, 3, 1.0e-5F, "upper lower equivalence");
    }
}

static void test_ssyr2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_ssyr2k: row-major upper/no-trans matches col-major lower/trans with swapped A/B");
    {
        float a[6] = {1.0F, 0.25F, -2.5F, 3.0F, -1.0F, 0.75F};
        float b[6] = {-1.5F, 2.0F, 0.5F, 1.25F, -0.75F, 3.0F};
        float c_col[9] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F, 3.0F, -2.0F, 0.5F};
        float c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75F, b, 2, a, 2, 0.5F, c_col, 3);
        cblas_ssyr2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 0.75F, a, 2, b, 2, 0.5F, c_row, 3);
        assert_triangle_close_f(c_row, c_col, 3, 3, 'L', 1.0e-5F, "row-major flip raw");
    }
}

int main(void) {
    srand(42);
    test_ssyr2k_k_zero_scales_triangle_by_beta();
    test_ssyr2k_upper_no_trans_matches_explicit_formula();
    test_ssyr2k_lower_trans_matches_explicit_formula();
    test_ssyr2k_upper_and_lower_storage_agree();
    test_ssyr2k_row_major_flip_matches_col_major();
    print_test_summary("ssyr2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

