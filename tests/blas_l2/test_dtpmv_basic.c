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

static double triangular_packed_entry_d(const double *ap, int n, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return 1.0;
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

    return 0.0;
}

static void assert_vector_close_d(const double *actual, const double *expected, int n, int incx, double tol,
                                  const char *prefix) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s x[%d]", prefix, i);
        ASSERT_EQ_DBL(actual[x_start + (i * incx)], expected[x_start + (i * incx)], tol, label);
    }
}

static void gather_vector_d(const double *x, int n, int incx, double *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        dense[i] = x[x_start + (i * incx)];
    }
}

static void scatter_vector_d(const double *dense, int n, int incx, double *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = dense[i];
    }
}

static void apply_tpmv_expected_d(char uplo, char trans, char diag, int n, const double *ap, const double *x, int incx,
                                  double *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_packed_entry_d(ap, n, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_packed_entry_d(ap, n, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_dtpmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("DTPMV basic");
    TEST_CASE("cblas_dtpmv: unit diagonal ignores stored upper packed diagonal values");
    {
        double ap[6] = {9.0, 1.0, 7.0, -0.5, 5.0, 3.0};
        double x[3] = {1.0, 2.0, -0.25};
        double expected[3];

        apply_tpmv_expected_d('U', 'N', 'U', 3, ap, x, 1, expected);
        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, ap, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "unit diag");
    }
}

static void test_dtpmv_transpose_matches_expected(void) {
    TEST_CASE("cblas_dtpmv: transpose uses the packed transpose structure");
    {
        double ap[6] = {2.0, 1.0, 4.0, -0.75, 5.0, 3.0};
        double x[3] = {1.0, -1.0, 0.5};
        double expected[3];

        apply_tpmv_expected_d('U', 'T', 'N', 3, ap, x, 1, expected);
        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "transpose");
    }
}

static void test_dtpmv_lower_negative_stride(void) {
    TEST_CASE("cblas_dtpmv: lower packed no-transpose supports negative stride");
    {
        double ap[6] = {2.0, 1.0, 3.0, -1.5, 6.0, 4.0};
        double x[3] = {3.0, -2.0, 1.0};
        double expected[3];

        apply_tpmv_expected_d('L', 'N', 'N', 3, ap, x, -1, expected);
        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap, x, -1);
        assert_vector_close_d(x, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_dtpmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_dtpmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double ap_lower[6] = {2.0, -1.0, 3.0, 0.75, 4.0, 5.0};
        double x_col[3] = {1.0, -2.0, 0.75};
        double x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_col, 1);
        cblas_dtpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, ap_lower, x_row, 1);
        assert_vector_close_d(x_row, x_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dtpmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_dtpmv: zero-dimension quick return leaves x unchanged");
    {
        double ap[1] = {INFINITY};
        double x[3] = {NAN, -0.0, DBL_TRUE_MIN};
        double original[3] = {NAN, -0.0, DBL_TRUE_MIN};

        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, ap, x, 1);
        ASSERT_TRUE(compare_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

static void test_dtpmv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_dtpmv: offset storage window with stride two matches expected result");
    {
        double ap[6] = {2.0, 1.0, 4.0, -0.75, 5.0, 3.0};
        double x_storage[7] = {-9.0, 1.0, 8.0, -1.0, 7.0, 0.5, 6.0};
        double x_dense[3];
        double expected[3];
        double expected_storage[7];

        gather_vector_d(&x_storage[1], 3, 2, x_dense);
        apply_tpmv_expected_d('U', 'T', 'N', 3, ap, x_dense, 1, expected);
        memcpy(expected_storage, x_storage, sizeof(x_storage));
        scatter_vector_d(expected, 3, 2, &expected_storage[1]);

        cblas_dtpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, ap, &x_storage[1], 2);
        assert_vector_close_d(&x_storage[1], &expected_storage[1], 3, 2, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(x_storage[0], -9.0, 1.0e-12, "offset guard before");
        ASSERT_EQ_DBL(x_storage[6], 6.0, 1.0e-12, "offset guard after");
    }
}

int main(void) {
    srand(42);
    test_dtpmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_dtpmv_transpose_matches_expected();
    test_dtpmv_lower_negative_stride();
    test_dtpmv_row_major_flips_uplo_and_transpose();
    test_dtpmv_zero_dimension_quick_return_leaves_x_unchanged();
    test_dtpmv_offset_storage_window_matches_expected();
    print_test_summary("dtpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

