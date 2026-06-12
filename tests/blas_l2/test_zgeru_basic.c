#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_matrix_close_d(const double_complex *actual, const double_complex *expected, int m, int n, int lda,
                                  double tol, const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_d(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void apply_geru_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int j = 0; j < n; ++j) {
        int x_index = x_start;
        double_complex scaled_y = alpha * y[y_index];

        for (int i = 0; i < m; ++i) {
            a[i + (j * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_row_major_geru_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                            const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int i = 0; i < m; ++i) {
        int y_index = y_start;
        double_complex scaled_x = alpha * x[x_index];

        for (int j = 0; j < n; ++j) {
            a[(i * lda) + j] += scaled_x * y[y_index];
            y_index += incy;
        }

        x_index += incx;
    }
}

static void assert_row_major_matrix_close_d(const double_complex *actual, const double_complex *expected, int m, int n,
                                            int lda, double tol, const char *label_prefix) {
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_d(actual[(i * lda) + j], expected[(i * lda) + j], tol, label);
        }
    }
}

static void test_zgeru_basic_update(void) {
    TEST_SUITE("ZGERU basic");
    TEST_CASE("cblas_zgeru: unconjugated rank-1 update");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        double_complex alpha = zc(1.0, -0.5);
        double_complex x[2] = {zc(1.0, 2.0), zc(-2.0, 0.5)};
        double_complex y[3] = {zc(0.5, -1.0), zc(3.0, 0.25), zc(-1.5, 2.0)};
        double_complex a[6] = {zc(1.0, 0.5), zc(2.0, -1.0), zc(-3.0, 1.5), zc(0.0, 2.0), zc(4.0, -0.5), zc(-2.0, 3.0)};
        double_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_geru_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_zgeru(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "basic");
    }
}

static void test_zgeru_negative_strides(void) {
    TEST_CASE("cblas_zgeru: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        double_complex alpha = zc(-0.75, 1.25);
        double_complex x[3] = {zc(2.0, -1.0), zc(-0.5, 0.25), zc(1.5, 2.0)};
        double_complex y[2] = {zc(3.0, 0.5), zc(-1.0, -2.0)};
        double_complex a[6] = {zc(0.0, 0.0), zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(4.0, 4.0), zc(5.0, 5.0)};
        double_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_geru_expected_d(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_zgeru(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);

        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "negative-stride");
    }
}

static void test_zgeru_zero_alpha_noop(void) {
    TEST_CASE("cblas_zgeru: zero alpha is a no-op");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double_complex alpha = zc(0.0, 0.0);
        double_complex x[2] = {zc(1.0, 1.0), zc(2.0, -1.0)};
        double_complex y[2] = {zc(-1.0, 0.5), zc(0.25, -2.0)};
        double_complex a[4] = {zc(1.0, 0.0), zc(2.0, 1.0), zc(3.0, -1.0), zc(4.0, 0.5)};
        double_complex expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_zgeru(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_d(a, expected, m, n, lda, 0.0, "zero-alpha");
    }
}

static void test_zgeru_row_major_update(void) {
    TEST_CASE("cblas_zgeru: row-major update");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        double_complex alpha = zc(0.25, -1.5);
        double_complex x[3] = {zc(1.0, -2.0), zc(-0.5, 0.75), zc(2.0, 1.5)};
        double_complex y[2] = {zc(-1.5, 0.5), zc(0.25, -3.0)};
        double_complex a[6] = {zc(0.0, 1.0), zc(2.0, -1.0), zc(-3.0, 0.5),
                               zc(1.5, 2.5), zc(4.0, -2.0), zc(-0.75, 1.25)};
        double_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_row_major_geru_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_zgeru(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_row_major_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "row-major");
    }
}

static void test_zgeru_zero_dimension_quick_return_leaves_a_unchanged(void) {
    TEST_CASE("cblas_zgeru: zero dimension quick return leaves matrix unchanged");
    {
        double_complex alpha = zc(1.0, -0.5);
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[2] = {zc(-INFINITY, NAN), zc(NAN, INFINITY)};
        double_complex a[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(-0.0, NAN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-0.0, NAN)};

        cblas_zgeru(CBLAS_COL_MAJOR, 0, 2, alpha, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected, 4, 0.0), "zero-dimension");
    }
}

static void test_zgeru_offset_windows_update_only_target_region(void) {
    TEST_CASE("cblas_zgeru: offset x/y and embedded matrix window update only target region");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        double_complex alpha = zc(-0.75, 1.25);
        double_complex x_storage[6] = {zc(-9.0, 1.0),  zc(2.0, -1.0), zc(8.0, -3.0),
                                       zc(-0.5, 0.25), zc(7.0, 4.0),  zc(6.0, 6.0)};
        double_complex y_storage[6] = {zc(-7.0, 2.0),  zc(3.0, 0.5), zc(5.0, -4.0),
                                       zc(-1.0, -2.0), zc(4.0, 3.0), zc(3.5, -2.5)};
        double_complex a_storage[12] = {zc(50.0, 0.0), zc(0.0, 0.0), zc(1.0, 1.0), zc(51.0, 0.0),
                                        zc(52.0, 0.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(53.0, 0.0),
                                        zc(54.0, 0.0), zc(4.0, 4.0), zc(5.0, 5.0), zc(55.0, 0.0)};
        double_complex expected_storage[12];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_geru_expected_d(m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_zgeru(CBLAS_COL_MAJOR, m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1], lda);

        assert_matrix_close_d(&a_storage[1], &expected_storage[1], m, n, lda, 1.0e-12, "offset window");
        assert_complex_close_d(a_storage[0], zc(50.0, 0.0), 1.0e-12, "a guard 0");
        assert_complex_close_d(a_storage[3], zc(51.0, 0.0), 1.0e-12, "a guard 3");
        assert_complex_close_d(a_storage[4], zc(52.0, 0.0), 1.0e-12, "a guard 4");
        assert_complex_close_d(a_storage[7], zc(53.0, 0.0), 1.0e-12, "a guard 7");
        assert_complex_close_d(a_storage[8], zc(54.0, 0.0), 1.0e-12, "a guard 8");
        assert_complex_close_d(a_storage[11], zc(55.0, 0.0), 1.0e-12, "a guard 11");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "x guard before");
        assert_complex_close_d(x_storage[5], zc(6.0, 6.0), 1.0e-12, "x guard after");
        assert_complex_close_d(y_storage[0], zc(-7.0, 2.0), 1.0e-12, "y guard before");
        assert_complex_close_d(y_storage[5], zc(3.5, -2.5), 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_zgeru_basic_update();
    test_zgeru_negative_strides();
    test_zgeru_zero_alpha_noop();
    test_zgeru_row_major_update();
    test_zgeru_zero_dimension_quick_return_leaves_a_unchanged();
    test_zgeru_offset_windows_update_only_target_region();
    print_test_summary("zgeru basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
