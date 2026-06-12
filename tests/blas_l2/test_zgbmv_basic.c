#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex band_at_d(int m, int n, int kl, int ku, const double_complex *a, int lda, int row, int col) {
    if (row < 0 || row >= m || col < 0 || col >= n) {
        return zc(0.0, 0.0);
    }
    if (row < col - ku || row > col + kl) {
        return zc(0.0, 0.0);
    }
    return a[(ku + row - col) + (col * lda)];
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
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

static void apply_gbmv_expected_d(char trans, int m, int n, int kl, int ku, double_complex alpha,
                                  const double_complex *a, int lda, const double_complex *x, int incx,
                                  double_complex beta, double_complex *y, int incy) {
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
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                sum += band_at_d(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double_complex sum = zc(0.0, 0.0);
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                double_complex a_value = band_at_d(m, n, kl, ku, a, lda, row, col);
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

static void test_zgbmv_no_transpose_banded_layout(void) {
    TEST_SUITE("ZGBMV basic");
    TEST_CASE("cblas_zgbmv: no-transpose respects band storage layout");
    {
        int m = 4;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        double_complex alpha = zc(1.0, -0.25);
        double_complex beta = zc(-0.5, 0.75);
        double_complex a[16] = {zc(0.0, 0.0),   zc(0.0, 0.0),  zc(7.0, -1.0), zc(8.0, 0.5),
                                zc(0.0, 0.0),   zc(3.0, 1.5),  zc(4.0, -2.0), zc(5.0, 0.25),
                                zc(1.0, -1.0),  zc(2.0, 0.5),  zc(-1.0, 1.0), zc(6.0, -0.75),
                                zc(-2.0, 0.25), zc(9.0, -1.5), zc(10.0, 2.0), zc(0.0, 0.0)};
        double_complex x[4] = {zc(1.0, 1.0), zc(-2.0, 0.5), zc(0.25, -1.5), zc(3.0, 2.0)};
        double_complex y[4] = {zc(0.5, 0.0), zc(-1.0, 0.25), zc(2.0, -0.5), zc(-0.75, 1.0)};
        double_complex expected[4];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 4, incy, 1.0e-12, "no-transpose");
    }
}

static void test_zgbmv_conj_trans_negative_strides(void) {
    TEST_CASE("cblas_zgbmv: conjugate transpose handles negative strides");
    {
        int m = 4;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = -1;
        int incy = -1;
        double_complex alpha = zc(-1.25, 0.5);
        double_complex beta = zc(0.25, -0.75);
        double_complex a[9] = {zc(0.0, 0.0), zc(4.0, -1.0),  zc(5.0, 0.5),  zc(1.0, 1.5), zc(2.0, -2.0),
                               zc(6.0, 1.0), zc(-3.0, 0.25), zc(3.5, -0.5), zc(0.0, 0.0)};
        double_complex x[4] = {zc(2.0, -1.0), zc(-1.5, 0.5), zc(0.75, 2.0), zc(-0.25, -3.0)};
        double_complex y[3] = {zc(1.0, -0.5), zc(-2.0, 1.0), zc(0.25, 0.75)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('C', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 3, incy, 1.0e-12, "conj-transpose");
    }
}

static void test_zgbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_zgbmv: zero alpha only applies beta scaling");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 1;
        int incy = 1;
        double_complex alpha = zc(0.0, 0.0);
        double_complex beta = zc(-0.5, 0.25);
        double_complex a[9] = {zc(0.0, 0.0), zc(4.0, -1.0),  zc(5.0, 0.5),  zc(1.0, 1.5), zc(2.0, -2.0),
                               zc(6.0, 1.0), zc(-3.0, 0.25), zc(3.5, -0.5), zc(0.0, 0.0)};
        double_complex x[3] = {zc(1.0, 2.0), zc(-2.0, 0.5), zc(0.25, -0.75)};
        double_complex y[3] = {zc(1.5, -0.5), zc(-1.0, 2.0), zc(0.75, 1.25)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 3, incy, 1.0e-14, "zero-alpha");
    }
}

static void test_zgbmv_row_major_flips_transpose_and_bands(void) {
    TEST_CASE("cblas_zgbmv: row-major matches flipped transpose and swapped bands");
    {
        int m = 3;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        double_complex alpha = zc(0.75, -1.25);
        double_complex beta = zc(-0.5, 0.25);
        double_complex a[16] = {zc(0.0, 0.0),   zc(0.0, 0.0),  zc(4.0, -1.0), zc(5.0, 0.5),
                                zc(0.0, 0.0),   zc(1.0, 1.5),  zc(2.0, -2.0), zc(6.0, 1.0),
                                zc(-3.0, 0.25), zc(3.5, -0.5), zc(7.0, 2.0),  zc(-1.0, 0.75),
                                zc(8.0, -1.5),  zc(9.0, 0.25), zc(10.0, 1.0), zc(0.0, 0.0)};
        double_complex x[4] = {zc(1.0, -0.5), zc(-2.0, 1.5), zc(0.25, 2.0), zc(3.0, -1.0)};
        double_complex y_col[3] = {zc(0.5, 1.0), zc(-1.0, 0.25), zc(2.0, -0.75)};
        double_complex y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, n, m, ku, kl, alpha, a, lda, x, incx, beta, y_col, incy);
        cblas_zgbmv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y_row, incy);

        assert_vector_close_d(y_row, y_col, 3, incy, 1.0e-12, "row-major");
    }
}

static void test_zgbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_zgbmv: zero dimension quick return leaves y unchanged");
    {
        int m = 0;
        int n = 2;
        double_complex alpha = zc(1.25, -0.5);
        double_complex beta = zc(-0.25, 0.75);
        double_complex a[4] = {zc(NAN, -INFINITY), zc(3.0, 1.0), zc(4.0, -2.0), zc(INFINITY, NAN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, 1, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, original, 3, 0.0), "zero-dimension y");
    }
}

static void test_zgbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_zgbmv: offset x/y windows and embedded band storage match expected result");
    {
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        double_complex alpha = zc(-1.25, 0.5);
        double_complex beta = zc(0.25, -0.25);
        double_complex a_storage[10] = {zc(50.0, 0.0), zc(40.0, 1.0), zc(3.0, -1.0), zc(4.0, 2.0),  zc(41.0, 2.0),
                                        zc(-2.0, 0.5), zc(5.0, -1.5), zc(42.0, 3.0), zc(43.0, 4.0), zc(51.0, 0.0)};
        double_complex x_storage[5] = {zc(-9.0, 1.0), zc(2.0, -1.0), zc(8.0, -3.0), zc(-1.5, 0.5), zc(7.0, 4.0)};
        double_complex y_storage[5] = {zc(-7.0, 2.0), zc(1.0, -3.0), zc(5.0, -4.0), zc(-2.0, 4.0), zc(4.0, 3.0)};
        double_complex expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gbmv_expected_d('N', m, n, kl, ku, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                              &expected_storage[1], incy);

        cblas_zgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], m, incy, 1.0e-12, "offset window");
        assert_complex_close_d(a_storage[0], zc(50.0, 0.0), 1.0e-12, "a guard before");
        assert_complex_close_d(a_storage[1], zc(40.0, 1.0), 1.0e-12, "a pad 0");
        assert_complex_close_d(a_storage[4], zc(41.0, 2.0), 1.0e-12, "a pad 1");
        assert_complex_close_d(a_storage[7], zc(42.0, 3.0), 1.0e-12, "a pad 2");
        assert_complex_close_d(a_storage[8], zc(43.0, 4.0), 1.0e-12, "a pad 3");
        assert_complex_close_d(a_storage[9], zc(51.0, 0.0), 1.0e-12, "a guard after");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "x guard before");
        assert_complex_close_d(x_storage[4], zc(7.0, 4.0), 1.0e-12, "x guard after");
        assert_complex_close_d(y_storage[0], zc(-7.0, 2.0), 1.0e-12, "y guard before");
        assert_complex_close_d(y_storage[4], zc(4.0, 3.0), 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_zgbmv_no_transpose_banded_layout();
    test_zgbmv_conj_trans_negative_strides();
    test_zgbmv_zero_alpha_scales_y_only();
    test_zgbmv_row_major_flips_transpose_and_bands();
    test_zgbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_zgbmv_offset_windows_match_expected();
    print_test_summary("zgbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
