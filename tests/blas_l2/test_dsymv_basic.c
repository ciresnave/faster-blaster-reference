
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double symmetric_matrix_entry_d(const double *a, int lda, int lower, int row, int col) {
    if (lower) {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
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

static void apply_symv_expected_d(char uplo, int n, double alpha, const double *a, int lda, const double *x, int incx,
                                  double beta, double *y, int incy) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_matrix_entry_d(a, lda, lower, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_dsymv_upper_respects_symmetric_storage(void) {
    TEST_SUITE("DSYMV basic");
    TEST_CASE("cblas_dsymv: upper path respects symmetric storage");
    {
        double a[9] = {2.0, 10.0, 11.0, 1.0, 3.0, 12.0, -2.0, 0.5, 4.0};
        double x[3] = {1.0, -2.0, 0.25};
        double y[3] = {0.5, -1.0, 2.0};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_d('U', 3, 1.25, a, 3, x, 1, -0.5, expected, 1);

        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25, a, 3, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper");
    }
}

static void test_dsymv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_dsymv: lower path supports negative strides");
    {
        double a[9] = {2.0, 1.0, -1.5, 13.0, 3.0, 0.25, 14.0, 15.0, 4.0};
        double x[3] = {3.0, -1.5, 0.75};
        double y[3] = {1.0, -2.0, 0.25};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_d('L', 3, -1.25, a, 3, x, -1, 0.25, expected, -1);

        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25, a, 3, x, -1, 0.25, y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_dsymv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_dsymv: zero alpha leaves only beta-scaled y");
    {
        double a[4] = {2.0, 10.0, 1.0, 3.0};
        double x[2] = {2.0, -1.0};
        double y[2] = {-0.5, 1.5};
        double expected[2];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_d('U', 2, 0.0, a, 2, x, 1, -0.5, expected, 1);

        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0, a, 2, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 2, 1, 1.0e-12, "zero alpha");
    }
}

static void test_dsymv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dsymv: row-major matches flipped uplo");
    {
        double x[3] = {1.0, -2.0, 0.25};
        double y_col[3] = {0.5, -1.0, 2.0};
        double y_row[3];
        double a_lower[9] = {2.0, 1.0, -1.5, 16.0, 3.0, 0.25, 17.0, 18.0, 4.0};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75, a_lower, 3, x, 1, -0.5, y_col, 1);
        cblas_dsymv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 0.75, a_lower, 3, x, 1, -0.5, y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dsymv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_dsymv: zero dimension quick return leaves y unchanged");
    {
        double alpha = 1.25;
        double beta = -0.5;
        double a[1] = {INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, a, 1, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "zero-dimension y unchanged");
    }
}

static void test_dsymv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_dsymv: offset x/y and embedded symmetric matrix window match expected result");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        double alpha = -1.25;
        double beta = 0.25;
        double a_storage[12] = {50.0, 0.0, 1.0, 51.0, 52.0, 2.0, 3.0, 53.0, 54.0, 10.0, 4.0, 55.0};
        double x_storage[5] = {-9.0, 3.0, 8.0, -1.5, 7.0};
        double y_storage[5] = {-7.0, 1.0, 5.0, -2.0, 4.0};
        double expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_symv_expected_d('U', n, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_dsymv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], n, incy, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(a_storage[0], 50.0, 1.0e-12, "a guard 0");
        ASSERT_EQ_DBL(a_storage[3], 51.0, 1.0e-12, "a guard 3");
        ASSERT_EQ_DBL(a_storage[4], 52.0, 1.0e-12, "a guard 4");
        ASSERT_EQ_DBL(a_storage[7], 53.0, 1.0e-12, "a guard 7");
        ASSERT_EQ_DBL(a_storage[8], 54.0, 1.0e-12, "a guard 8");
        ASSERT_EQ_DBL(a_storage[11], 55.0, 1.0e-12, "a guard 11");
        ASSERT_EQ_DBL(x_storage[0], -9.0, 1.0e-12, "x guard before");
        ASSERT_EQ_DBL(x_storage[4], 7.0, 1.0e-12, "x guard after");
        ASSERT_EQ_DBL(y_storage[0], -7.0, 1.0e-12, "y guard before");
        ASSERT_EQ_DBL(y_storage[4], 4.0, 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_dsymv_upper_respects_symmetric_storage();
    test_dsymv_lower_supports_negative_strides();
    test_dsymv_zero_alpha_scales_y_only();
    test_dsymv_row_major_flips_uplo();
    test_dsymv_zero_dimension_quick_return_leaves_y_unchanged();
    test_dsymv_offset_windows_match_expected();
    print_test_summary("dsymv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

