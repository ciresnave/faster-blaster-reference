
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static void assert_stored_triangle_close_d(const double *actual, const double *expected, int n, int lda, int lower,
                                           double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void apply_syr2_expected_d(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy,
                                  double *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (col * lda)] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                                    (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
        }
    }
}

static void test_dsyr2_upper_updates_stored_triangle(void) {
    TEST_SUITE("DSYR2 basic");
    TEST_CASE("cblas_dsyr2: upper update modifies only the stored symmetric triangle");
    {
        double a[9] = {1.0, 50.0, 51.0, 2.0, 3.0, 52.0, -4.0, 0.75, 5.0};
        double expected[9];
        double x[3] = {1.0, -0.5, 2.5};
        double y[3] = {-1.5, 2.0, 0.75};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_d('U', 3, 0.75, x, 1, y, 1, expected, 3);

        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 0.75, x, 1, y, 1, a, 3);
        assert_stored_triangle_close_d(a, expected, 3, 3, 0, 1.0e-12, "upper update");
    }
}

static void test_dsyr2_lower_negative_strides(void) {
    TEST_CASE("cblas_dsyr2: lower update supports negative strides");
    {
        double a[9] = {2.0, 1.0, -2.0, 60.0, 4.0, 0.25, 61.0, 62.0, 6.0};
        double expected[9];
        double x[3] = {3.0, -2.0, 1.0};
        double y[3] = {-0.5, 2.25, 0.75};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_d('L', 3, -1.0, x, -1, y, -1, expected, 3);

        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.0, x, -1, y, -1, a, 3);
        assert_stored_triangle_close_d(a, expected, 3, 3, 1, 1.0e-12, "lower neg stride");
    }
}

static void test_dsyr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dsyr2: row-major matches flipped uplo");
    {
        double a_col[9] = {2.0, 1.5, -1.0, 70.0, 3.0, 0.5, 71.0, 72.0, 4.0};
        double a_row[9];
        double x[3] = {0.5, -1.5, 3.0};
        double y[3] = {-2.0, 1.25, 0.5};

        memcpy(a_row, a_col, sizeof(a_col));
        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1.25, x, 1, y, 1, a_col, 3);
        cblas_dsyr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1.25, x, 1, y, 1, a_row, 3);
        assert_stored_triangle_close_d(a_row, a_col, 3, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dsyr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_dsyr2: zero alpha leaves matrix unchanged");
    {
        double a[4] = {1.0, 80.0, -3.0, 4.0};
        double original[4];
        double x[2] = {2.0, -1.0};
        double y[2] = {-0.5, 1.5};

        memcpy(original, a, sizeof(a));
        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0, x, 1, y, 1, a, 2);
        assert_stored_triangle_close_d(a, original, 2, 2, 0, 1.0e-12, "zero alpha");
    }
}

static void test_dsyr2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_dsyr2: zero dimension quick return leaves matrix unchanged");
    {
        double a[4] = {NAN, 80.0, -0.0, INFINITY};
        double original[4] = {NAN, 80.0, -0.0, INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[2] = {-INFINITY, NAN};

        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 0.75, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_double_array_ieee(a, original, 4, 0.0), "zero dimension");
    }
}

static void test_dsyr2_offset_vectors_update_only_target_triangle(void) {
    TEST_CASE("cblas_dsyr2: offset vectors and embedded matrix window update only target triangle");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        double alpha = -1.0;
        double x_storage[5] = {-9.0, 3.0, 8.0, -2.0, 7.0};
        double y_storage[5] = {-7.0, -0.5, 5.0, 2.25, 4.0};
        double a_storage[12] = {50.0, 0.0, 1.0, 51.0, 52.0, 2.0, 3.0, 53.0, 54.0, 60.0, 4.0, 55.0};
        double expected_storage[12];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_syr2_expected_d('L', n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_dsyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1],
                    lda);

        assert_stored_triangle_close_d(&a_storage[1], &expected_storage[1], n, lda, 1, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(a_storage[0], 50.0, 1.0e-12, "a guard 0");
        ASSERT_EQ_DBL(a_storage[3], 51.0, 1.0e-12, "a guard 3");
        ASSERT_EQ_DBL(a_storage[4], 52.0, 1.0e-12, "a guard 4");
        ASSERT_EQ_DBL(a_storage[7], 53.0, 1.0e-12, "a guard 7");
        ASSERT_EQ_DBL(a_storage[8], 54.0, 1.0e-12, "a guard 8");
        ASSERT_EQ_DBL(a_storage[9], 60.0, 1.0e-12, "a untouched upper entry");
        ASSERT_EQ_DBL(a_storage[11], 55.0, 1.0e-12, "a guard 11");
        ASSERT_EQ_DBL(x_storage[0], -9.0, 1.0e-12, "x guard before");
        ASSERT_EQ_DBL(x_storage[4], 7.0, 1.0e-12, "x guard after");
        ASSERT_EQ_DBL(y_storage[0], -7.0, 1.0e-12, "y guard before");
        ASSERT_EQ_DBL(y_storage[4], 4.0, 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_dsyr2_upper_updates_stored_triangle();
    test_dsyr2_lower_negative_strides();
    test_dsyr2_row_major_flips_uplo();
    test_dsyr2_zero_alpha_noop();
    test_dsyr2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_dsyr2_offset_vectors_update_only_target_triangle();
    print_test_summary("dsyr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

