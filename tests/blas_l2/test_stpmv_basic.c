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

static float triangular_packed_entry_f(const float *ap, int n, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return 1.0F;
        }

        if (upper) {
            return ap[((col * (col + 1)) / 2) + row];
        }

        return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
    }

    if (upper) {
        if (row < col) {
            return ap[((col * (col + 1)) / 2) + row];
        }
    } else {
        if (row > col) {
            return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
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

static void apply_tpmv_expected_f(char uplo, char trans, char diag, int n, const float *ap, const float *x, int incx,
                                  float *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;

        for (int col = 0; col < n; ++col) {
            float a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_packed_entry_f(ap, n, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_packed_entry_f(ap, n, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_stpmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("STPMV basic");
    TEST_CASE("cblas_stpmv: unit diagonal ignores stored upper packed diagonal values");
    {
        float ap[6] = {9.0F, 1.0F, 7.0F, -0.5F, 5.0F, 3.0F};
        float x[3] = {1.0F, 2.0F, -0.25F};
        float expected[3];

        apply_tpmv_expected_f('U', 'N', 'U', 3, ap, x, 1, expected);
        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, ap, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "unit diag");
    }
}

static void test_stpmv_transpose_matches_expected(void) {
    TEST_CASE("cblas_stpmv: transpose uses the packed transpose structure");
    {
        float ap[6] = {2.0F, 1.0F, 4.0F, -0.75F, 5.0F, 3.0F};
        float x[3] = {1.0F, -1.0F, 0.5F};
        float expected[3];

        apply_tpmv_expected_f('U', 'T', 'N', 3, ap, x, 1, expected);
        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap, x, 1);
        assert_vector_close_f(x, expected, 3, 1, 1.0e-5F, "transpose");
    }
}

static void test_stpmv_lower_negative_stride(void) {
    TEST_CASE("cblas_stpmv: lower packed no-transpose supports negative stride");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -1.5F, 6.0F, 4.0F};
        float x[3] = {3.0F, -2.0F, 1.0F};
        float expected[3];

        apply_tpmv_expected_f('L', 'N', 'N', 3, ap, x, -1, expected);
        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap, x, -1);
        assert_vector_close_f(x, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_stpmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_stpmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        float ap_lower[6] = {2.0F, -1.0F, 3.0F, 0.75F, 4.0F, 5.0F};
        float x_col[3] = {1.0F, -2.0F, 0.75F};
        float x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_col, 1);
        cblas_stpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_row, 1);
        assert_vector_close_f(x_row, x_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_stpmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_stpmv: zero-dimension quick return leaves x unchanged");
    {
        float ap[1] = {INFINITY};
        float x[3] = {NAN, -0.0F, FLT_TRUE_MIN};
        float original[3] = {NAN, -0.0F, FLT_TRUE_MIN};

        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, ap, x, 1);
        ASSERT_TRUE(compare_float_array_ieee(x, original, 3, 0.0F), "zero-dimension x");
    }
}

static void test_stpmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_stpmv: offset storage window with stride two matches expected result");
    {
        float ap[6] = {2.0F, 1.0F, 4.0F, -0.75F, 5.0F, 3.0F};
        float x_storage[7] = {-9.0F, 1.0F, 8.0F, -1.0F, 7.0F, 0.5F, 6.0F};
        float x_dense[3];
        float expected[3];
        float expected_storage[7];

        gather_vector_f(&x_storage[1], 3, 2, x_dense);
        apply_tpmv_expected_f('U', 'T', 'N', 3, ap, x_dense, 1, expected);
        memcpy(expected_storage, x_storage, sizeof(x_storage));
        scatter_vector_f(expected, 3, 2, &expected_storage[1]);

        cblas_stpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap, &x_storage[1], 2);
        assert_vector_close_f(&x_storage[1], &expected_storage[1], 3, 2, 1.0e-5F, "offset window");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "offset guard before");
        ASSERT_EQ_FLT(x_storage[6], 6.0F, 1.0e-6F, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_stpmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_stpmv_transpose_matches_expected();
    test_stpmv_lower_negative_stride();
    test_stpmv_row_major_flips_uplo_and_transpose();
    test_stpmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_stpmv_offset_storage_window_matches_expected();
    print_test_summary("stpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

