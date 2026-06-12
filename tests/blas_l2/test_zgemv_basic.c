#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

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

static void assert_complex_ieee_equal_d(double_complex actual, double_complex expected, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_double(actual, expected, 0.0), label);
}

static void assert_vector_close_d(const double_complex *actual, const double_complex *expected, int n, int inc,
                                  double tol, const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        assert_complex_close_d(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_gemv_expected_d(char trans, int m, int n, double_complex alpha, const double_complex *a, int lda,
                                  const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int conjugate = (trans == 'C' || trans == 'c');
    int transpose = (trans == 'T' || trans == 't' || conjugate);
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double_complex sum = zc(0.0, 0.0);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                double_complex a_value = a[row + (col * lda)];
                if (conjugate) {
                    a_value = conj(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void apply_row_major_gemv_expected_d(char trans, int m, int n, double_complex alpha, const double_complex *a,
                                            int lda, const double_complex *x, int incx, double_complex beta,
                                            double_complex *y, int incy) {
    int conjugate = (trans == 'C' || trans == 'c');
    int transpose = (trans == 'T' || trans == 't' || conjugate);
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (creal(alpha) == 0.0 && cimag(alpha) == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[(row * lda) + col] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double_complex sum = zc(0.0, 0.0);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                double_complex a_value = a[(row * lda) + col];
                if (conjugate) {
                    a_value = conj(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_zgemv_no_transpose_with_beta(void) {
    TEST_SUITE("ZGEMV basic");
    TEST_CASE("cblas_zgemv: no-transpose with complex alpha/beta");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        double_complex alpha = zc(1.0, -0.5);
        double_complex beta = zc(-0.25, 0.5);
        double_complex a[6] = {zc(1.0, 2.0), zc(4.0, -1.0), zc(-2.0, 1.0), zc(0.0, 3.0), zc(5.0, -2.0), zc(-1.0, 4.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(0.5, 2.0), zc(-3.0, 0.25)};
        double_complex y[2] = {zc(2.0, 1.0), zc(-1.5, 0.5)};
        double_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('N', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 2, incy, 1.0e-12, "no-transpose");
    }
}

static void test_zgemv_conj_trans_negative_strides(void) {
    TEST_CASE("cblas_zgemv: conjugate transpose with negative strides");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        double_complex alpha = zc(-0.75, 1.25);
        double_complex beta = zc(0.5, -0.25);
        double_complex a[6] = {zc(2.0, -1.0), zc(1.0, 3.0),  zc(-4.0, 0.5),
                               zc(2.5, -2.0), zc(0.25, 1.5), zc(-3.0, -0.5)};
        double_complex x[2] = {zc(1.0, 2.0), zc(-2.0, 0.75)};
        double_complex y[3] = {zc(0.5, 0.25), zc(-1.0, 1.5), zc(2.0, -0.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('C', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgemv(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 3, incy, 1.0e-12, "conj-transpose");
    }
}

static void test_zgemv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_zgemv: zero alpha only scales y by beta");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        double_complex alpha = zc(0.0, 0.0);
        double_complex beta = zc(-1.0, 0.5);
        double_complex a[4] = {zc(1.0, 1.0), zc(2.0, 2.0), zc(3.0, 3.0), zc(4.0, 4.0)};
        double_complex x[2] = {zc(5.0, -1.0), zc(-2.0, 3.0)};
        double_complex y[2] = {zc(1.5, -0.5), zc(-3.0, 2.0)};
        double_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('N', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 2, incy, 1.0e-14, "zero-alpha");
    }
}

static void test_zgemv_row_major_conj_trans(void) {
    TEST_CASE("cblas_zgemv: row-major conjugate transpose");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        double_complex alpha = zc(0.75, -1.5);
        double_complex beta = zc(-0.25, 0.5);
        double_complex a[6] = {zc(1.0, 2.0), zc(-3.0, 0.5), zc(0.25, -1.0), zc(2.0, 1.5), zc(-4.0, -0.5), zc(3.0, 2.0)};
        double_complex x[3] = {zc(1.0, -0.25), zc(-2.0, 1.0), zc(0.5, 3.0)};
        double_complex y[2] = {zc(-1.0, 0.25), zc(2.5, -1.5)};
        double_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_row_major_gemv_expected_d('C', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgemv(CBLAS_ROW_MAJOR, CBLAS_CONJ_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 2, incy, 1.0e-12, "row-major-conj-transpose");
    }
}

static void test_zgemv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_zgemv: zero dimension quick return leaves y unchanged");
    {
        double_complex alpha = zc(1.5, -0.75);
        double_complex beta = zc(-0.5, 0.25);
        double_complex a[1] = {zc(INFINITY, NAN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, 0, 2, alpha, a, 1, x, 1, beta, y, 1);
        assert_complex_ieee_equal_d(y[0], zc(NAN, -0.0), "zero-dimension y[0]");
        assert_complex_ieee_equal_d(y[1], zc(INFINITY, -INFINITY), "zero-dimension y[1]");
        assert_complex_ieee_equal_d(y[2], zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), "zero-dimension y[2]");
    }
}

static void test_zgemv_offset_storage_window_matches_expected(void) {
    TEST_CASE("cblas_zgemv: offset storage windows with stride two match expected result");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = 2;
        int incy = 2;
        double_complex alpha = zc(-0.75, 1.25);
        double_complex beta = zc(0.5, -0.25);
        double_complex a[6] = {zc(2.0, -1.0), zc(1.0, 3.0),  zc(-4.0, 0.5),
                               zc(2.5, -2.0), zc(0.25, 1.5), zc(-3.0, -0.5)};
        double_complex x_storage[7] = {zc(-9.0, 1.0), zc(1.0, 2.0),  zc(8.0, -3.0), zc(-2.0, 0.75),
                                       zc(7.0, 4.0),  zc(0.5, -1.5), zc(6.0, 6.0)};
        double_complex y_storage[7] = {zc(-7.0, 2.0), zc(0.5, 0.25), zc(5.0, -4.0), zc(-1.0, 1.5),
                                       zc(4.0, 3.0),  zc(2.0, -0.5), zc(3.5, -2.5)};
        double_complex expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gemv_expected_d('C', m, n, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_zgemv(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, m, n, alpha, a, lda, &x_storage[1], incx, beta, &y_storage[1],
                    incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], 3, incy, 1.0e-12, "offset window");
        assert_complex_close_d(y_storage[0], zc(-7.0, 2.0), 1.0e-12, "y guard before");
        assert_complex_close_d(y_storage[6], zc(3.5, -2.5), 1.0e-12, "y guard after");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "x guard before");
        assert_complex_close_d(x_storage[6], zc(6.0, 6.0), 1.0e-12, "x guard after");
    }
}

int main(void) {
    srand(42);
    test_zgemv_no_transpose_with_beta();
    test_zgemv_conj_trans_negative_strides();
    test_zgemv_zero_alpha_scales_y_only();
    test_zgemv_row_major_conj_trans();
    test_zgemv_zero_dimension_quick_return_leaves_y_unchanged();
    test_zgemv_offset_storage_window_matches_expected();
    print_test_summary("zgemv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
