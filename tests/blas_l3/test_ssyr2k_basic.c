
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_CONJ_TRANS = 113,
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
        float c[9] = {NAN, 9.0F, 8.0F, -0.0F, INFINITY, 7.0F, -INFINITY, 1.0F, -1.0F};
        float c_in[9];
        float expected[9] = {0};
        float expected_storage[9];

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('U', 'N', 3, 0, 2.0F, a, 3, b, 3, -0.5F, c_in, 3, expected);
        memcpy(expected_storage, c_in, sizeof(c_in));
        expected_storage[0] = expected[0];
        expected_storage[3] = expected[3];
        expected_storage[4] = expected[4];
        expected_storage[6] = expected[6];
        expected_storage[7] = expected[7];
        expected_storage[8] = expected[8];

        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, 2.0F, a, 3, b, 3, -0.5F, c, 3);
        ASSERT_TRUE(compare_float_array_ieee(c, expected_storage, 9, 0.0F), "k zero beta scale");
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

static void test_ssyr2k_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_ssyr2k: zero dimension quick return leaves C unchanged");
    {
        float a[1] = {123.0F};
        float b[1] = {-42.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 2, 1.25F, a, 1, b, 1, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "zero dimension");
    }
}

static void test_ssyr2k_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_ssyr2k: invalid ldc leaves C unchanged");
    {
        float a[4] = {1.0F, -1.5F, 0.25F, 2.5F};
        float b[4] = {-0.25F, 0.75F, 2.0F, 1.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "invalid ldc");
    }
}

static void test_ssyr2k_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("cblas_ssyr2k: conjugate-transpose alias matches transpose formula for real inputs");
    {
        float a[6] = {1.0F, 0.25F, -2.5F, 3.0F, -1.0F, 0.75F};
        float b[6] = {-1.5F, 2.0F, 0.5F, 1.25F, -0.75F, 3.0F};
        float c[9] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F, 3.0F, -2.0F, 0.5F};
        float c_in[9];
        float expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('L', 'T', 3, 2, 0.75F, a, 2, b, 2, 0.5F, c_in, 3, expected);
        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, 0.75F, a, 2, b, 2, 0.5F, c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'L', 1.0e-5F, "conjugate alias");
    }
}

static void test_ssyr2k_offset_triangle_matches_expected(void) {
    TEST_CASE("cblas_ssyr2k: embedded upper triangle with padded leading dimensions matches expected");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        float alpha = 1.25F;
        float beta = -0.5F;
        float a_storage[8] = {50.0F, 1.0F, -1.5F, 41.0F, 0.25F, 2.5F, 42.0F, 51.0F};
        float b_storage[8] = {60.0F, -0.25F, 0.75F, 61.0F, 2.0F, 1.0F, 62.0F, 63.0F};
        float c_storage[10] = {70.0F, 0.5F, 71.0F, 72.0F, 73.0F, -1.0F, 2.0F, 74.0F, 75.0F, 76.0F};
        float a_expected[8];
        float b_expected[8];
        float c_expected[10];
        float c_in[10];
        float expected[4] = {0};

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        memcpy(c_in, c_storage, sizeof(c_storage));
        expected_syr2k_f('U', 'N', n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb, beta, &c_in[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_ssyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb,
                     beta, &c_storage[1], ldc);

        ASSERT_TRUE(compare_float_array_ieee(a_storage, a_expected, 8, 0.0F), "embedded upper A storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(b_storage, b_expected, 8, 0.0F), "embedded upper B storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(c_storage, c_expected, 10, 1.0e-5F),
                    "embedded upper C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_ssyr2k_k_zero_scales_triangle_by_beta();
    test_ssyr2k_upper_no_trans_matches_explicit_formula();
    test_ssyr2k_lower_trans_matches_explicit_formula();
    test_ssyr2k_upper_and_lower_storage_agree();
    test_ssyr2k_row_major_flip_matches_col_major();
    test_ssyr2k_zero_dimension_quick_return_leaves_c_unchanged();
    test_ssyr2k_invalid_ldc_leaves_c_unchanged();
    test_ssyr2k_conjugate_transpose_alias_matches_formula();
    test_ssyr2k_offset_triangle_matches_expected();
    print_test_summary("ssyr2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

