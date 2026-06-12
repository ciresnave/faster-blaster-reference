
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double symmetric_banded_entry_d(const double *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return 0.0;
}

static void assert_close_d(double actual, double expected, double tol, const char *label) {
    ASSERT_EQ_DBL(actual, expected, tol, label);
}

static void assert_vector_close_d(const double *actual, const double *expected, int n, int incy, double tol,
                                  const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_close_d(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_hbmv_expected_d(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x,
                                  int incx, double beta, double *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_banded_entry_d(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_dhbmv_upper_matches_expected(void) {
    TEST_SUITE("DHBMV basic");
    TEST_CASE("cblas_dhbmv: upper symmetric banded multiply matches explicit expansion");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        char uplo = 'U';
        double alpha = 1.5;
        double beta = -0.25;
        double a[6] = {0.0, 1.0, 0.5, 3.0, 4.0, 5.0};
        double x[3] = {1.0, -2.0, 0.75};
        double y[3] = {1.0, 0.5, -1.5};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_d(uplo, n, k, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_dhbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, a, lda, x, incx, beta, y, incy);
        assert_vector_close_d(y, expected, n, incy, 1.0e-12, "upper");
    }
}

static void test_dhbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_dhbmv: lower symmetric banded multiply supports negative strides");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        double alpha = -0.5;
        double beta = 0.75;
        double a[6] = {2.0, 1.0, 3.0, -1.5, 6.0, 0.0};
        double x[3] = {3.0, -2.0, 1.0};
        double y[3] = {1.0, -3.0, 2.0};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_d('L', n, k, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_dhbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, n, k, alpha, a, lda, x, incx, beta, y, incy);
        assert_vector_close_d(y, expected, n, incy, 1.0e-12, "lower neg stride");
    }
}

static void test_cblas_dhbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dhbmv: row-major matches flipped-uplo column-major path");
    {
        double a_lower[6] = {2.0, 1.0, 4.0, -1.0, 5.0, 0.0};
        double x[3] = {1.0, -2.0, 0.75};
        double y_col[3] = {1.0, 2.0, -3.0};
        double y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_dhbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, 1.0, a_lower, 2, x, 1, 0.0, y_col, 1);
        cblas_dhbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, 1.0, a_lower, 2, x, 1, 0.0, y_row, 1);

        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dhbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_dhbmv: zero dimension quick return leaves y unchanged");
    {
        double a[2] = {NAN, INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        cblas_dhbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, 1.5, a, 2, x, 1, -0.25, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "zero-dimension y unchanged");
    }
}

static void test_dhbmv_offset_subset_windows(void) {
    TEST_CASE("cblas_dhbmv: offset subset uses only embedded x and y windows");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = 2;
        int incy = 2;
        double alpha = 1.5;
        double beta = -0.25;
        double a[6] = {0.0, 1.0, 0.5, 3.0, 4.0, 5.0};
        double x_storage[7] = {90.0, 1.0, 80.0, -2.0, 70.0, 0.75, 60.0};
        double y_storage[7] = {50.0, 1.0, 40.0, 0.5, 30.0, -1.5, 20.0};
        double expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_hbmv_expected_d('U', n, k, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_dhbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, a, lda, &x_storage[1], incx, beta, &y_storage[1], incy);
        assert_vector_close_d(&y_storage[1], &expected_storage[1], n, incy, 1.0e-12, "offset-subset");
        ASSERT_EQ_DBL(y_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard y[0]");
        ASSERT_EQ_DBL(y_storage[2], expected_storage[2], 1.0e-12, "offset-subset guard y[2]");
        ASSERT_EQ_DBL(y_storage[4], expected_storage[4], 1.0e-12, "offset-subset guard y[4]");
        ASSERT_EQ_DBL(y_storage[6], expected_storage[6], 1.0e-12, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_dhbmv_upper_matches_expected();
    test_dhbmv_lower_negative_strides();
    test_cblas_dhbmv_row_major_flips_uplo();
    test_dhbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_dhbmv_offset_subset_windows();
    print_test_summary("dhbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

