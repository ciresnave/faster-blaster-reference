
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }
    return ((col * n) - ((col * (col - 1)) / 2)) + (row - col);
}

static double symmetric_packed_entry_d(const double *ap, int upper, int n, int row, int col) {
    int lo = (row <= col) ? row : col;
    int hi = (row <= col) ? col : row;

    if (row <= col) {
        return upper ? ap[packed_index(1, n, lo, hi)] : ap[packed_index(0, n, hi, lo)];
    }
    return upper ? ap[packed_index(1, n, lo, hi)] : ap[packed_index(0, n, hi, lo)];
}

static void assert_vector_close_d(const double *actual, const double *expected, int n, int incy, double tol,
                                  const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        ASSERT_EQ_DBL(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_spmv_expected_d(char uplo, int n, double alpha, const double *ap, const double *x, int incx,
                                  double beta, double *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry_d(ap, upper, n, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_dspmv_upper_respects_packed_storage(void) {
    TEST_SUITE("DSPMV basic");
    TEST_CASE("cblas_dspmv: upper packed storage matches dense symmetric multiply");
    {
        double ap[6] = {2.0, 1.0, 3.0, -2.0, 0.5, 4.0};
        double x[3] = {1.0, -2.0, 0.25};
        double y[3] = {0.5, -1.0, 2.0};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_d('U', 3, 1.25, ap, x, 1, -0.5, expected, 1);

        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25, ap, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper");
    }
}

static void test_dspmv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_dspmv: lower packed storage supports negative strides");
    {
        double ap[6] = {2.0, 1.0, 3.0, -1.5, 0.25, 4.0};
        double x[3] = {3.0, -1.5, 0.75};
        double y[3] = {1.0, -2.0, 0.25};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_d('L', 3, -1.25, ap, x, -1, 0.25, expected, -1);

        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25, ap, x, -1, 0.25, y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_dspmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_dspmv: zero alpha leaves only beta-scaled y");
    {
        double ap[3] = {2.0, 1.0, 3.0};
        double x[2] = {2.0, -1.0};
        double y[2] = {-0.5, 1.5};
        double expected[2];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_d('U', 2, 0.0, ap, x, 1, -0.5, expected, 1);

        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0, ap, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 2, 1, 1.0e-12, "zero alpha");
    }
}

static void test_dspmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dspmv: row-major matches flipped packed triangle");
    {
        double x[3] = {1.0, -2.0, 0.25};
        double y_col[3] = {0.5, -1.0, 2.0};
        double y_row[3];
        double ap_lower[6] = {2.0, 1.0, 3.0, -1.5, 0.25, 4.0};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75, ap_lower, x, 1, -0.5, y_col, 1);
        cblas_dspmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 0.75, ap_lower, x, 1, -0.5, y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dspmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_dspmv: zero dimension quick return leaves y unchanged");
    {
        double alpha = 1.25;
        double beta = -0.5;
        double ap[1] = {INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, ap, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "zero-dimension y unchanged");
    }
}

static void test_dspmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_dspmv: offset x/y and packed symmetric window match expected result");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        double alpha = -1.25;
        double beta = 0.25;
        double ap_storage[5] = {50.0, 2.0, 1.0, 3.0, 51.0};
        double x_storage[5] = {-9.0, 3.0, 8.0, -1.5, 7.0};
        double y_storage[5] = {-7.0, 1.0, 5.0, -2.0, 4.0};
        double expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_spmv_expected_d('L', n, alpha, &ap_storage[1], &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_dspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, n, alpha, &ap_storage[1], &x_storage[1], incx, beta, &y_storage[1],
                    incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], n, incy, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(ap_storage[0], 50.0, 1.0e-12, "ap guard before");
        ASSERT_EQ_DBL(ap_storage[4], 51.0, 1.0e-12, "ap guard after");
        ASSERT_EQ_DBL(x_storage[0], -9.0, 1.0e-12, "x guard before");
        ASSERT_EQ_DBL(x_storage[4], 7.0, 1.0e-12, "x guard after");
        ASSERT_EQ_DBL(y_storage[0], -7.0, 1.0e-12, "y guard before");
        ASSERT_EQ_DBL(y_storage[4], 4.0, 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_dspmv_upper_respects_packed_storage();
    test_dspmv_lower_supports_negative_strides();
    test_dspmv_zero_alpha_scales_y_only();
    test_dspmv_row_major_flips_uplo();
    test_dspmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_dspmv_offset_windows_match_expected();
    print_test_summary("dspmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

