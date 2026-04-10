#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_LEFT = 141,
    CBLAS_RIGHT = 142,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static float triangular_dense_entry_f(const float *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0F;
}

static void assert_matrix_close_f(const float *actual, const float *expected, int m, int n, int lda, float tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void apply_trsm_operator_f(char side, char uplo, char transa, char diag, int m, int n, const float *a, int lda,
                                  const float *x, int ldx, float *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    float a_val = (transa == 'N' || transa == 'n')
                                      ? triangular_dense_entry_f(a, lda, upper, unit_diag, row, k)
                                      : triangular_dense_entry_f(a, lda, upper, unit_diag, k, row);
                    sum += a_val * x[k + (col * ldx)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    float a_val = (transa == 'N' || transa == 'n')
                                      ? triangular_dense_entry_f(a, lda, upper, unit_diag, k, col)
                                      : triangular_dense_entry_f(a, lda, upper, unit_diag, col, k);
                    sum += x[row + (k * ldx)] * a_val;
                }
            }

            out[row + (col * m)] = sum;
        }
    }
}

static void test_strsm_alpha_zero_zeros_output(void) {
    TEST_SUITE("STRSM basic");
    TEST_CASE("cblas_strsm: alpha zero clears the output matrix");
    {
        float a[4] = {7.0F, 0.0F, -1.0F, 3.0F};
        float b[4] = {1.0F, 3.0F, -2.0F, 4.0F};
        float expected[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cblas_strsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 0.0F, a, 2, b, 2);
        assert_matrix_close_f(b, expected, 2, 2, 2, 1.0e-6F, "alpha zero");
    }
}

static void test_strsm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_strsm: left upper unit diagonal ignores stored diagonal values");
    {
        float a[9] = {9.0F, 0.0F, 0.0F, 1.0F, 7.0F, 0.0F, -0.5F, 5.0F, 3.0F};
        float rhs[6] = {1.0F, 2.0F, -0.25F, 0.5F, -1.0F, 3.0F};
        float reconstructed[6];
        float expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = rhs[idx];
        }

        cblas_strsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, 1.0F, a, 3, rhs, 3);
        apply_trsm_operator_f('L', 'U', 'N', 'U', 3, 2, a, 3, rhs, 3, reconstructed);
        assert_matrix_close_f(reconstructed, expected, 3, 2, 3, 1.0e-5F, "left unit reconstruct");
    }
}

static void test_strsm_left_upper_transpose(void) {
    TEST_CASE("cblas_strsm: left upper transpose solve reconstructs alpha-scaled RHS");
    {
        float a[9] = {2.0F, 0.0F, 0.0F, 1.0F, 4.0F, 0.0F, -0.75F, 5.0F, 3.0F};
        float rhs[6] = {1.0F, -1.0F, 0.5F, 2.0F, 1.5F, -0.5F};
        float reconstructed[6];
        float expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = 0.5F * rhs[idx];
        }

        cblas_strsm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, 0.5F, a, 3, rhs, 3);
        apply_trsm_operator_f('L', 'U', 'T', 'N', 3, 2, a, 3, rhs, 3, reconstructed);
        assert_matrix_close_f(reconstructed, expected, 3, 2, 3, 1.0e-5F, "left transpose reconstruct");
    }
}

static void test_strsm_right_lower_nonunit(void) {
    TEST_CASE("cblas_strsm: right lower no-transpose reconstructs alpha-scaled RHS");
    {
        float a[4] = {2.0F, 1.0F, 0.0F, 3.0F};
        float rhs[6] = {3.0F, -2.0F, 1.0F, 0.25F, 2.5F, -0.75F};
        float reconstructed[6];
        float expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = 0.5F * rhs[idx];
        }

        cblas_strsm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, 0.5F, a, 2, rhs,
                    3);
        apply_trsm_operator_f('R', 'L', 'N', 'N', 3, 2, a, 2, rhs, 3, reconstructed);
        assert_matrix_close_f(reconstructed, expected, 3, 2, 3, 1.0e-5F, "right lower reconstruct");
    }
}

static void test_strsm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_strsm: row-major left upper no-trans matches col-major right lower transpose for square matrices");
    {
        float a[4] = {2.0F, -1.0F, 0.0F, 3.0F};
        float rhs_col[4] = {1.0F, -2.0F, 0.75F, -1.5F};
        float rhs_row[4];

        memcpy(rhs_row, rhs_col, sizeof(rhs_col));
        cblas_strsm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0F, a, 2, rhs_col,
                    2);
        cblas_strsm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0F, a, 2, rhs_row,
                    2);
        assert_matrix_close_f(rhs_row, rhs_col, 2, 2, 2, 1.0e-5F, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_strsm_alpha_zero_zeros_output();
    test_strsm_left_upper_unit_diagonal();
    test_strsm_left_upper_transpose();
    test_strsm_right_lower_nonunit();
    test_strsm_row_major_flip_matches_col_major();
    print_test_summary("strsm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

