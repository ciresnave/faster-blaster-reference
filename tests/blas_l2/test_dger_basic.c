
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102 };

static void assert_matrix_close_d(const double *actual, const double *expected, int m, int n, int lda, double tol,
                                  const char *label_prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void assert_row_major_matrix_close_d(const double *actual, const double *expected, int m, int n, int lda,
                                            double tol, const char *label_prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];

            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, row, col);
            ASSERT_EQ_DBL(actual[(row * lda) + col], expected[(row * lda) + col], tol, label);
        }
    }
}

static void apply_ger_expected_d(int m, int n, double alpha, const double *x, int incx, const double *y, int incy,
                                 double *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        double scaled_y = alpha * y[y_index];

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_row_major_ger_expected_d(int m, int n, double alpha, const double *x, int incx, const double *y,
                                           int incy, double *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int row = 0; row < m; ++row) {
        int y_index = y_start;
        double scaled_x = alpha * x[x_index];

        for (int col = 0; col < n; ++col) {
            a[(row * lda) + col] += scaled_x * y[y_index];
            y_index += incy;
        }

        x_index += incx;
    }
}

static void test_dger_basic_update(void) {
    TEST_SUITE("DGER basic");
    TEST_CASE("cblas_dger: rank-1 update modifies full matrix");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        double alpha = 1.25;
        double x[2] = {1.0, -2.0};
        double y[3] = {0.5, 3.0, -1.5};
        double a[6] = {1.0, 2.0, -3.0, 0.0, 4.0, -2.0};
        double expected[6];

        memcpy(expected, a, sizeof(a));
        apply_ger_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_dger(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "basic");
    }
}

static void test_dger_negative_strides(void) {
    TEST_CASE("cblas_dger: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        double alpha = -0.75;
        double x[3] = {2.0, -0.5, 1.5};
        double y[2] = {3.0, -1.0};
        double a[6] = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
        double expected[6];

        memcpy(expected, a, sizeof(a));
        apply_ger_expected_d(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_dger(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);
        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "negative-stride");
    }
}

static void test_dger_zero_alpha_noop(void) {
    TEST_CASE("cblas_dger: zero alpha is a no-op");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double expected[4];
        double x[2] = {1.0, 2.0};
        double y[2] = {-1.0, 0.25};

        memcpy(expected, a, sizeof(a));
        cblas_dger(CBLAS_COL_MAJOR, m, n, 0.0, x, 1, y, 1, a, lda);
        assert_matrix_close_d(a, expected, m, n, lda, 0.0, "zero-alpha");
    }
}

static void test_dger_row_major_update(void) {
    TEST_CASE("cblas_dger: row-major update");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        double alpha = 0.25;
        double x[3] = {1.0, -0.5, 2.0};
        double y[2] = {-1.5, 0.25};
        double a[6] = {0.0, 2.0, -3.0, 1.5, 4.0, -0.75};
        double expected[6];

        memcpy(expected, a, sizeof(a));
        apply_row_major_ger_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_dger(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_row_major_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "row-major");
    }
}

int main(void) {
    srand(42);
    test_dger_basic_update();
    test_dger_negative_strides();
    test_dger_zero_alpha_noop();
    test_dger_row_major_update();
    print_test_summary("dger basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

