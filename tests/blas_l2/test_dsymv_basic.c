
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

int main(void) {
    srand(42);
    test_dsymv_upper_respects_symmetric_storage();
    test_dsymv_lower_supports_negative_strides();
    test_dsymv_zero_alpha_scales_y_only();
    test_dsymv_row_major_flips_uplo();
    print_test_summary("dsymv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

