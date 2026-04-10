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

static void apply_gerc_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int j = 0; j < n; ++j) {
        int x_index = x_start;
        double_complex scaled_y = alpha * conj(y[y_index]);

        for (int i = 0; i < m; ++i) {
            a[i + (j * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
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

static void apply_row_major_gerc_expected_d(int m, int n, double_complex alpha, const double_complex *x, int incx,
                                            const double_complex *y, int incy, double_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int i = 0; i < m; ++i) {
        int y_index = y_start;
        double_complex scaled_x = alpha * x[x_index];

        for (int j = 0; j < n; ++j) {
            a[(i * lda) + j] += scaled_x * conj(y[y_index]);
            y_index += incy;
        }

        x_index += incx;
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

static void test_zgerc_conjugated_update(void) {
    TEST_SUITE("ZGERC basic");
    TEST_CASE("cblas_zgerc: conjugated rank-1 update differs from geru");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double_complex alpha = zc(1.0, 0.75);
        double_complex x[2] = {zc(1.0, -2.0), zc(0.5, 3.0)};
        double_complex y[2] = {zc(-1.0, 1.5), zc(2.0, -0.25)};
        double_complex a[4] = {zc(1.0, 0.0), zc(2.0, 1.0), zc(3.0, -1.0), zc(4.0, 0.5)};
        double_complex expected[4];
        double_complex unconjugated[4];

        memcpy(expected, a, sizeof(a));
        memcpy(unconjugated, a, sizeof(a));
        apply_gerc_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);
        apply_geru_expected_d(m, n, alpha, x, 1, y, 1, unconjugated, lda);

        cblas_zgerc(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "basic");
        ASSERT_TRUE(fabs(creal(expected[0]) - creal(unconjugated[0])) > 1.0e-12 ||
                        fabs(cimag(expected[0]) - cimag(unconjugated[0])) > 1.0e-12,
                    "gerc expected differs from geru for complex y");
    }
}

static void test_zgerc_negative_strides(void) {
    TEST_CASE("cblas_zgerc: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        double_complex alpha = zc(-0.5, 1.5);
        double_complex x[3] = {zc(2.0, -1.0), zc(-0.5, 0.25), zc(1.5, 2.0)};
        double_complex y[2] = {zc(3.0, 0.5), zc(-1.0, -2.0)};
        double_complex a[6] = {zc(0.0, 0.0), zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(4.0, 4.0), zc(5.0, 5.0)};
        double_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_gerc_expected_d(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_zgerc(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);

        assert_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "negative-stride");
    }
}

static void test_zgerc_zero_alpha_noop(void) {
    TEST_CASE("cblas_zgerc: zero alpha is a no-op");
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
        cblas_zgerc(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_d(a, expected, m, n, lda, 0.0, "zero-alpha");
    }
}

static void test_zgerc_row_major_conjugation(void) {
    TEST_CASE("cblas_zgerc: row-major keeps conjugation on y");
    {
        int m = 2;
        int n = 3;
        int lda = 3;
        double_complex alpha = zc(-0.75, 0.5);
        double_complex x[2] = {zc(1.0, -2.0), zc(0.5, 1.5)};
        double_complex y[3] = {zc(-1.0, 0.25), zc(2.5, -3.0), zc(0.75, 1.25)};
        double_complex a[6] = {zc(0.5, -1.0), zc(2.0, 0.0), zc(-3.0, 2.0), zc(1.0, 1.0), zc(-0.5, 0.5), zc(4.0, -2.0)};
        double_complex expected[6];
        double_complex unconjugated[6];

        memcpy(expected, a, sizeof(a));
        memcpy(unconjugated, a, sizeof(a));
        apply_row_major_gerc_expected_d(m, n, alpha, x, 1, y, 1, expected, lda);
        apply_row_major_geru_expected_d(m, n, alpha, x, 1, y, 1, unconjugated, lda);

        cblas_zgerc(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_row_major_matrix_close_d(a, expected, m, n, lda, 1.0e-12, "row-major");
        ASSERT_TRUE(fabs(creal(expected[1]) - creal(unconjugated[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1]) - cimag(unconjugated[1])) > 1.0e-12,
                    "row-major zgerc differs from zgeru for complex y");
    }
}

int main(void) {
    srand(42);
    test_zgerc_conjugated_update();
    test_zgerc_negative_strides();
    test_zgerc_zero_alpha_noop();
    test_zgerc_row_major_conjugation();
    print_test_summary("zgerc basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
