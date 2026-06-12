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

static void gather_vector_f(const float *x, int n, int incx, float *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void scatter_vector_f(const float *dense, int n, int incx, float *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = dense[i];
    }
}

static void assert_dense_vector_close_f(const float *actual, const float *expected, int n, float tol,
                                        const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void apply_trsv_operator_f(char uplo, char trans, char diag, int n, const float *a, int lda, const float *x,
                                  int incx, float *out_dense) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;

        for (int col = 0; col < n; ++col) {
            float a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_dense_entry_f(a, lda, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_dense_entry_f(a, lda, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_strsv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("STRSV basic");
    TEST_CASE("cblas_strsv: upper unit diagonal ignores stored diagonal values");
    {
        float a[9] = {9.0F, 0.0F, 0.0F, 1.0F, 7.0F, 0.0F, -0.5F, 5.0F, 3.0F};
        float rhs[3] = {1.0F, 2.0F, -0.25F};
        float reconstructed[3];

        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, a, 3, rhs, 1);
        apply_trsv_operator_f('U', 'N', 'U', 3, a, 3, rhs, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float[]){1.0F, 2.0F, -0.25F}, 3, 1.0e-5F, "unit diag reconstruct");
    }
}

static void test_strsv_lower_transpose_matches_expected(void) {
    TEST_CASE("cblas_strsv: lower transpose solve reconstructs original rhs");
    {
        float a[9] = {2.0F, -1.0F, 0.75F, 0.0F, 3.0F, 1.5F, 0.0F, 0.0F, 4.0F};
        float rhs[3] = {2.0F, -1.5F, 3.25F};
        float reconstructed[3];

        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, rhs, 1);
        apply_trsv_operator_f('L', 'T', 'N', 3, a, 3, rhs, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float[]){2.0F, -1.5F, 3.25F}, 3, 1.0e-5F,
                                    "lower transpose reconstruct");
    }
}

static void test_strsv_upper_transpose_matches_expected(void) {
    TEST_CASE("cblas_strsv: upper transpose solve reconstructs original rhs");
    {
        float a[9] = {2.5F, 0.0F, 0.0F, -1.0F, 3.0F, 0.0F, 0.5F, 1.25F, 4.0F};
        float rhs[3] = {1.0F, 2.5F, -0.75F};
        float reconstructed[3];

        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, rhs, 1);
        apply_trsv_operator_f('U', 'T', 'N', 3, a, 3, rhs, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float[]){1.0F, 2.5F, -0.75F}, 3, 1.0e-5F,
                                    "upper transpose reconstruct");
    }
}

static void test_strsv_lower_negative_stride(void) {
    TEST_CASE("cblas_strsv: lower triangular no-transpose supports negative stride");
    {
        float a[9] = {2.0F, 1.0F, -0.5F, 0.0F, 3.0F, 2.0F, 0.0F, 0.0F, 4.0F};
        float dense_rhs[3] = {1.0F, -2.0F, 3.5F};
        float x_storage[3] = {0.0F, 0.0F, 0.0F};
        float solved[3];
        float reconstructed[3];

        scatter_vector_f(dense_rhs, 3, -1, x_storage);
        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a, 3, x_storage, -1);
        gather_vector_f(x_storage, 3, -1, solved);
        apply_trsv_operator_f('L', 'N', 'N', 3, a, 3, solved, 1, reconstructed);
        assert_dense_vector_close_f(reconstructed, dense_rhs, 3, 1.0e-5F, "lower neg stride reconstruct");
    }
}

static void test_strsv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_strsv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float a_lower[9] = {2.0F, -1.0F, 0.75F, 0.0F, 3.0F, 1.25F, 0.0F, 0.0F, 5.0F};
        float rhs_col[3] = {1.0F, -2.0F, 0.5F};
        float rhs_row[3];
        float col_dense[3];
        float row_dense[3];

        memcpy(rhs_row, rhs_col, sizeof(rhs_col));
        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, rhs_col, 1);
        cblas_strsv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, rhs_row, 1);
        gather_vector_f(rhs_col, 3, 1, col_dense);
        gather_vector_f(rhs_row, 3, 1, row_dense);
        assert_dense_vector_close_f(row_dense, col_dense, 3, 1.0e-5F, "row-major flip");
    }
}

static void test_strsv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_strsv: zero-dimension quick return leaves x unchanged");
    {
        float a[1] = {INFINITY};
        float x[3] = {NAN, -0.0F, FLT_TRUE_MIN};
        float original[3] = {NAN, -0.0F, FLT_TRUE_MIN};

        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_strsv_offset_storage_window_reconstructs_rhs(void) {
    TEST_CASE("cblas_strsv: offset storage window with stride two reconstructs rhs");
    {
        float a[9] = {2.5F, 0.0F, 0.0F, -1.0F, 3.0F, 0.0F, 0.5F, 1.25F, 4.0F};
        float rhs_storage[7] = {-9.0F, 1.0F, 8.0F, 2.5F, 7.0F, -0.75F, 6.0F};
        float reconstructed[3];

        cblas_strsv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, &rhs_storage[1], 2);
        apply_trsv_operator_f('U', 'T', 'N', 3, a, 3, &rhs_storage[1], 2, reconstructed);
        assert_dense_vector_close_f(reconstructed, (float[]){1.0F, 2.5F, -0.75F}, 3, 1.0e-5F, "offset reconstruct");
        ASSERT_EQ_FLT(rhs_storage[0], -9.0F, 1.0e-6F, "offset guard before");
        ASSERT_EQ_FLT(rhs_storage[6], 6.0F, 1.0e-6F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_strsv_upper_unit_diagonal_ignores_stored_diagonal();
    test_strsv_lower_transpose_matches_expected();
    test_strsv_upper_transpose_matches_expected();
    test_strsv_lower_negative_stride();
    test_strsv_row_major_flips_uplo_and_transpose();
    test_strsv_zero_dimension_quick_return_leaves_x_unchanged();
    test_strsv_offset_storage_window_reconstructs_rhs();
    print_test_summary("strsv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
