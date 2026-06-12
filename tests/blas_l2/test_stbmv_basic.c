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

static float triangular_banded_entry_f(const float *a, int lda, int k, int upper, int unit_diag, int row, int col) {
    int column_offset = col * lda;

    if (row == col) {
        if (unit_diag) {
            return 1.0F;
        }

        return upper ? a[k + column_offset] : a[column_offset];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + column_offset];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + column_offset];
        }
    }

    return 0.0F;
}

static void assert_vector_close_f(const float *actual, const float *expected, int n, int incx, float tol,
                                  const char *prefix) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s x[%d]", prefix, i);
        ASSERT_EQ_FLT(actual[x_start + (i * incx)], expected[x_start + (i * incx)], tol, label);
    }
}

static void apply_tbmv_expected_f(char uplo, char trans, char diag, int n, int k, const float *a, int lda,
                                  const float *x, int incx, float *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;

        for (int col = 0; col < n; ++col) {
            float a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_banded_entry_f(a, lda, k, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_banded_entry_f(a, lda, k, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_stbmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("STBMV basic");
    TEST_CASE("cblas_stbmv: unit diagonal ignores stored upper-band diagonal values");
    {
        float a[6] = {0.0F, 9.0F, 1.0F, 7.0F, -0.5F, 5.0F};
        float x[3] = {1.0F, 2.0F, -0.25F};
        float expected[3];

        apply_tbmv_expected_f('U', 'N', 'U', 3, 1, a, 2, x, 1, expected);
        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "unit diag");
    }
}

static void test_stbmv_transpose_matches_expected(void) {
    TEST_CASE("cblas_stbmv: transpose uses the transposed band structure");
    {
        float a[6] = {0.0F, 2.0F, 1.0F, 4.0F, -0.75F, 5.0F};
        float x[3] = {1.0F, -1.0F, 0.5F};
        float expected[3];

        apply_tbmv_expected_f('U', 'T', 'N', 3, 1, a, 2, x, 1, expected);
        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "transpose");
    }
}

static void test_stbmv_lower_negative_stride(void) {
    TEST_CASE("cblas_stbmv: lower-band no-transpose supports negative stride");
    {
        float a[6] = {2.0F, 1.0F, 3.0F, -1.5F, 6.0F, 0.0F};
        float x[3] = {3.0F, -2.0F, 1.0F};
        float expected[3];

        apply_tbmv_expected_f('L', 'N', 'N', 3, 1, a, 2, x, -1, expected);
        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, -1);
        assert_vector_close_f(x, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_stbmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_stbmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float a_lower[6] = {2.0F, -1.0F, 3.0F, 0.75F, 4.0F, 0.0F};
        float x_col[3] = {1.0F, -2.0F, 0.75F};
        float x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_col, 1);
        cblas_stbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_row, 1);
        assert_vector_close_f(x_row, x_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_stbmv_k_equals_zero_uses_diagonal_only(void) {
    TEST_CASE("cblas_stbmv: k = 0 diagonal-only band uses only diagonal entries");
    {
        float a[3] = {2.0F, -3.0F, 4.5F};
        float x[3] = {1.5F, -2.0F, 0.25F};
        float expected[3];

        apply_tbmv_expected_f('L', 'N', 'N', 3, 0, a, 1, x, 1, expected);
        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "k=0 diagonal");
    }
}

static void test_stbmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_stbmv: zero-dimension quick return leaves x unchanged");
    {
        float a[1] = {INFINITY};
        float x[3] = {NAN, -0.0F, FLT_TRUE_MIN};
        float original[3] = {NAN, -0.0F, FLT_TRUE_MIN};

        cblas_stbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

int main(void) {
    srand(42);
    test_stbmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_stbmv_transpose_matches_expected();
    test_stbmv_lower_negative_stride();
    test_stbmv_row_major_flips_uplo_and_transpose();
    test_stbmv_k_equals_zero_uses_diagonal_only();
    test_stbmv_zero_dimension_quick_return_leaves_x_unchanged();
    print_test_summary("stbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

