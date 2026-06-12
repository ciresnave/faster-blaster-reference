
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static void assert_packed_close_d(const double *actual, const double *expected, int count, double tol,
                                  const char *prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, index);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, label);
    }
}

static void apply_spr2_expected_d(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy,
                                  double *ap) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int kk = 0;

    if (uplo == 'U' || uplo == 'u') {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row <= col; ++row) {
                ap[kk++] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                            (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
            }
        }
    } else {
        for (int col = 0; col < n; ++col) {
            for (int row = col; row < n; ++row) {
                ap[kk++] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                            (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
            }
        }
    }
}

static void test_dspr2_upper_packed_update(void) {
    TEST_SUITE("DSPR2 basic");
    TEST_CASE("cblas_dspr2: upper packed update matches symmetric rank-2 expansion");
    {
        double ap[6] = {1.0, 2.0, 3.0, -4.0, 0.75, 5.0};
        double expected[6];
        double x[3] = {1.0, -0.5, 2.5};
        double y[3] = {-1.5, 2.0, 0.75};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_d('U', 3, 0.75, x, 1, y, 1, expected);

        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 0.75, x, 1, y, 1, ap);
        assert_packed_close_d(ap, expected, 6, 1.0e-12, "upper packed");
    }
}

static void test_dspr2_lower_negative_strides(void) {
    TEST_CASE("cblas_dspr2: lower packed update supports negative strides");
    {
        double ap[6] = {2.0, 1.0, -2.0, 4.0, 0.25, 6.0};
        double expected[6];
        double x[3] = {3.0, -2.0, 1.0};
        double y[3] = {-0.5, 2.25, 0.75};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_d('L', 3, -1.25, x, -1, y, -1, expected);

        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25, x, -1, y, -1, ap);
        assert_packed_close_d(ap, expected, 6, 1.0e-12, "lower neg stride");
    }
}

static void test_dspr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_dspr2: row-major packed update matches flipped uplo");
    {
        double ap_col[6] = {2.0, 1.5, 3.0, -1.0, 0.5, 4.0};
        double ap_row[6];
        double x[3] = {0.5, -1.5, 3.0};
        double y[3] = {-2.0, 1.25, 0.5};

        memcpy(ap_row, ap_col, sizeof(ap_col));
        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1.25, x, 1, y, 1, ap_col);
        cblas_dspr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1.25, x, 1, y, 1, ap_row);
        assert_packed_close_d(ap_row, ap_col, 6, 1.0e-12, "row-major flip");
    }
}

static void test_dspr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_dspr2: zero alpha leaves packed matrix unchanged");
    {
        double ap[3] = {1.0, -3.0, 4.0};
        double original[3];
        double x[2] = {2.0, -1.0};
        double y[2] = {-0.5, 1.5};

        memcpy(original, ap, sizeof(ap));
        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0, x, 1, y, 1, ap);
        assert_packed_close_d(ap, original, 3, 1.0e-12, "zero alpha");
    }
}

static void test_dspr2_zero_dimension_quick_return_leaves_packed_matrix_unchanged(void) {
    TEST_CASE("cblas_dspr2: zero dimension quick return leaves packed matrix unchanged");
    {
        double ap[3] = {NAN, -0.0, INFINITY};
        double original[3] = {NAN, -0.0, INFINITY};
        double x[2] = {NAN, INFINITY};
        double y[2] = {-INFINITY, NAN};

        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 0.75, x, 1, y, 1, ap);
        ASSERT_TRUE(compare_double_array_ieee(ap, original, 3, 0.0), "zero dimension");
    }
}

static void test_dspr2_offset_vectors_update_only_target_window(void) {
    TEST_CASE("cblas_dspr2: offset vectors update only the packed target window");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        double alpha = -1.25;
        double x_storage[5] = {-9.0, 3.0, 8.0, -2.0, 7.0};
        double y_storage[5] = {-7.0, -0.5, 5.0, 2.25, 4.0};
        double ap_storage[5] = {50.0, 2.0, 1.0, 3.0, 51.0};
        double expected_storage[5];

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_spr2_expected_d('L', n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1]);

        cblas_dspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &ap_storage[1]);

        assert_packed_close_d(&ap_storage[1], &expected_storage[1], 3, 1.0e-12, "offset window");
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
    test_dspr2_upper_packed_update();
    test_dspr2_lower_negative_strides();
    test_dspr2_row_major_flips_uplo();
    test_dspr2_zero_alpha_noop();
    test_dspr2_zero_dimension_quick_return_leaves_packed_matrix_unchanged();
    test_dspr2_offset_vectors_update_only_target_window();
    print_test_summary("dspr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

