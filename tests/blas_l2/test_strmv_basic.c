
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

static void assert_dense_vector_close_f(const float *actual, const float *expected, int n, float tol,
                                        const char *prefix) {
    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void apply_trmv_operator_f(char uplo, char trans, char diag, int n, const float *a, int lda, const float *x,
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
                int trans_row = col;
                int trans_col = row;
                a_val = triangular_dense_entry_f(a, lda, upper, unit_diag, trans_row, trans_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_strmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("STRMV basic");
    TEST_CASE("cblas_strmv: upper unit diagonal ignores stored diagonal values");
    {
        float a[9] = {9.0F, 0.0F, 0.0F, 1.0F, 7.0F, 0.0F, -0.5F, 5.0F, 3.0F};
        float x[3] = {1.0F, 2.0F, -0.25F};
        float original[3];
        float result[3];

        memcpy(original, x, sizeof(x));
        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, a, 3, x, 1);
        apply_trmv_operator_f('U', 'N', 'U', 3, a, 3, original, 1, result);
        assert_dense_vector_close_f(x, result, 3, 1.0e-6F, "unit diag result");
    }
}

static void test_strmv_transpose_matches_expected(void) {
    TEST_CASE("cblas_strmv: transpose uses mirrored triangular entries");
    {
        float a[9] = {2.0F, 0.0F, 0.0F, 1.0F, 4.0F, 0.0F, -0.75F, 5.0F, 3.0F};
        float x[3] = {1.0F, -1.0F, 0.5F};
        float original[3];
        float expected[3];

        memcpy(original, x, sizeof(x));
        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, x, 1);
        apply_trmv_operator_f('U', 'T', 'N', 3, a, 3, original, 1, expected);
        assert_dense_vector_close_f(x, expected, 3, 1.0e-6F, "transpose result");
    }
}

static void test_strmv_lower_negative_stride(void) {
    TEST_CASE("cblas_strmv: lower triangular no-transpose supports negative stride");
    {
        float a[9] = {2.0F, 1.0F, -1.5F, 0.0F, 3.0F, 6.0F, 0.0F, 0.0F, 4.0F};
        float x[3] = {3.0F, -2.0F, 1.0F};
        float original[3];
        float gathered[3];
        float expected[3];

        memcpy(original, x, sizeof(x));
        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a, 3, x, -1);
        apply_trmv_operator_f('L', 'N', 'N', 3, a, 3, original, -1, expected);
        gather_vector_f(x, 3, -1, gathered);
        assert_dense_vector_close_f(gathered, expected, 3, 1.0e-6F, "lower neg stride result");
    }
}

static void test_strmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_strmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float a_lower[9] = {2.0F, -1.0F, 0.75F, 0.0F, 3.0F, 4.0F, 0.0F, 0.0F, 5.0F};
        float x_col[3] = {1.0F, -2.0F, 0.75F};
        float x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_col, 1);
        cblas_strmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, a_lower, 3, x_row, 1);
        assert_dense_vector_close_f(x_row, x_col, 3, 1.0e-6F, "row-major flip");
    }
}

static void test_strmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_strmv: zero-dimension quick return leaves x unchanged");
    {
        float a[1] = {INFINITY};
        float x[3] = {NAN, -0.0F, FLT_TRUE_MIN};
        float original[3] = {NAN, -0.0F, FLT_TRUE_MIN};

        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_strmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_strmv: offset storage window with stride two matches expected result");
    {
        float a[9] = {2.0F, 0.0F, 0.0F, 1.0F, 4.0F, 0.0F, -0.75F, 5.0F, 3.0F};
        float x_storage[7] = {-9.0F, 1.0F, 8.0F, -1.0F, 7.0F, 0.5F, 6.0F};
        float x_dense[3];
        float actual_dense[3];
        float expected[3];

        gather_vector_f(&x_storage[1], 3, 2, x_dense);
        apply_trmv_operator_f('U', 'T', 'N', 3, a, 3, x_dense, 1, expected);

        cblas_strmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, a, 3, &x_storage[1], 2);
        gather_vector_f(&x_storage[1], 3, 2, actual_dense);
        assert_dense_vector_close_f(actual_dense, expected, 3, 1.0e-6F, "offset window");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "offset guard before");
        ASSERT_EQ_FLT(x_storage[6], 6.0F, 1.0e-6F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_strmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_strmv_transpose_matches_expected();
    test_strmv_lower_negative_stride();
    test_strmv_row_major_flips_uplo_and_transpose();
    test_strmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_strmv_offset_storage_window_matches_expected();
    print_test_summary("strmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
