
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

static void assert_vector_close_d(const double *actual, const double *expected, int n, int inc, double tol,
                                  const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_sbmv_expected_d(char uplo, int n, int k, double alpha, const double *a, int lda, const double *x,
                                  int incx, double beta, double *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        int y_index = y_start + (row * incy);
        int col_begin = (row - k > 0) ? (row - k) : 0;
        int col_end = (row + k < n) ? (row + k) : (n - 1);
        int x_index = x_start + (col_begin * incx);

        for (int col = col_begin; col <= col_end; ++col) {
            sum += symmetric_banded_entry_d(a, lda, k, upper, row, col) * x[x_index];
            x_index += incx;
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_dsbmv_upper_respects_banded_storage(void) {
    TEST_SUITE("DSBMV basic");
    TEST_CASE("cblas_dsbmv: upper symmetric banded multiply respects storage layout");
    {
        double a[12] = {0.0, 0.0, 4.0, 5.0, 0.0, 1.0, -2.0, 6.0, 3.0, -1.5, 7.0, 8.0};
        double x[4] = {1.0, -2.0, 0.25, 3.0};
        double y[4] = {0.5, -1.0, 2.0, -0.75};
        double expected[4];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_d('U', 4, 2, 1.25, a, 3, x, 1, -0.5, expected, 1);

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 4, 2, 1.25, a, 3, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 4, 1, 1.0e-12, "upper");
    }
}

static void test_dsbmv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_dsbmv: lower symmetric banded multiply supports negative strides");
    {
        double a[12] = {3.0, 1.0, 4.0, -2.0, 5.0, -1.5, 6.0, 0.5, 7.0, 2.0, 8.0, 0.0};
        double x[4] = {2.0, -1.5, 0.75, -0.25};
        double y[4] = {1.0, -2.0, 0.25, 3.5};
        double expected[4];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_d('L', 4, 2, -1.25, a, 3, x, -1, 0.25, expected, -1);

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 4, 2, -1.25, a, 3, x, -1, 0.25, y, -1);
        assert_vector_close_d(y, expected, 4, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_dsbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_dsbmv: zero alpha only applies beta scaling");
    {
        double a[9] = {0.0, 4.0, 5.0, 1.0, 2.0, 6.0, -3.0, 3.5, 7.0};
        double x[3] = {1.0, -2.0, 0.25};
        double y[3] = {1.5, -1.0, 0.75};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_d('U', 3, 2, 0.0, a, 3, x, 1, -0.5, expected, 1);

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 2, 0.0, a, 3, x, 1, -0.5, y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "zero-alpha");
    }
}

static void test_dsbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dsbmv: row-major matches flipped uplo");
    {
        double a_lower[12] = {4.0, 1.0, 5.0, -2.0, 6.0, 3.0, 7.0, -1.5, 8.0, 2.5, 9.0, 0.0};
        double x[4] = {1.0, -2.0, 0.25, 3.0};
        double y_col[4] = {0.5, -1.0, 2.0, -0.75};
        double y_row[4];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 4, 2, 0.75, a_lower, 3, x, 1, -0.5, y_col, 1);
        cblas_dsbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 4, 2, 0.75, a_lower, 3, x, 1, -0.5, y_row, 1);

        assert_vector_close_d(y_row, y_col, 4, 1, 1.0e-12, "row-major");
    }
}

static void test_dsbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_dsbmv: zero dimension quick return leaves y unchanged");
    {
        double alpha = 1.25;
        double beta = -0.5;
        double a[2] = {NAN, INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[3] = {NAN, -0.0, DBL_TRUE_MIN};
        double original[3] = {NAN, -0.0, DBL_TRUE_MIN};

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, original, 3, 0.0), "zero-dimension y");
    }
}

static void test_dsbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_dsbmv: offset x/y and embedded band window match expected result");
    {
        int n = 2;
        int k = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        double alpha = -1.25;
        double beta = 0.25;
        double a_storage[8] = {50.0, 0.0, 0.0, 4.0, 51.0, 1.0, 3.0, 52.0};
        double x_storage[5] = {-9.0, 2.0, 8.0, -1.5, 7.0};
        double y_storage[5] = {-7.0, 1.0, 5.0, -2.0, 4.0};
        double expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_sbmv_expected_d('U', n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1],
                              incy);

        cblas_dsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], n, incy, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(a_storage[0], 50.0, 1.0e-12, "a guard before");
        ASSERT_EQ_DBL(a_storage[7], 52.0, 1.0e-12, "a guard after");
        ASSERT_EQ_DBL(x_storage[0], -9.0, 1.0e-12, "x guard before");
        ASSERT_EQ_DBL(x_storage[4], 7.0, 1.0e-12, "x guard after");
        ASSERT_EQ_DBL(y_storage[0], -7.0, 1.0e-12, "y guard before");
        ASSERT_EQ_DBL(y_storage[4], 4.0, 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_dsbmv_upper_respects_banded_storage();
    test_dsbmv_lower_supports_negative_strides();
    test_dsbmv_zero_alpha_scales_y_only();
    test_dsbmv_row_major_flips_uplo();
    test_dsbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_dsbmv_offset_windows_match_expected();
    print_test_summary("dsbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

