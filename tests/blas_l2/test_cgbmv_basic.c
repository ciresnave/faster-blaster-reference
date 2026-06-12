#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex band_at_f(int m, int n, int kl, int ku, const float_complex *a, int lda, int row, int col) {
    if (row < 0 || row >= m || col < 0 || col >= n) {
        return fc(0.0F, 0.0F);
    }
    if (row < col - ku || row > col + kl) {
        return fc(0.0F, 0.0F);
    }
    return a[(ku + row - col) + (col * lda)];
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_vector_close_f(const float_complex *actual, const float_complex *expected, int n, int inc, float tol,
                                  const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        assert_complex_close_f(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_gbmv_expected_f(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *a,
                                  int lda, const float_complex *x, int incx, float_complex beta, float_complex *y,
                                  int incy) {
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

    if (crealf(alpha) == 0.0F && cimagf(alpha) == 0.0F) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            float_complex sum = fc(0.0F, 0.0F);
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                sum += band_at_f(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            float_complex sum = fc(0.0F, 0.0F);
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                float_complex a_value = band_at_f(m, n, kl, ku, a, lda, row, col);
                if (conjugate) {
                    a_value = conjf(a_value);
                }
                sum += a_value * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_cgbmv_no_transpose_banded_layout(void) {
    TEST_SUITE("CGBMV basic");
    TEST_CASE("cblas_cgbmv: no-transpose respects band storage layout");
    {
        int m = 4;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        float_complex alpha = fc(1.0F, -0.25F);
        float_complex beta = fc(-0.5F, 0.75F);
        float_complex a[16] = {fc(0.0F, 0.0F),   fc(0.0F, 0.0F),  fc(7.0F, -1.0F), fc(8.0F, 0.5F),
                               fc(0.0F, 0.0F),   fc(3.0F, 1.5F),  fc(4.0F, -2.0F), fc(5.0F, 0.25F),
                               fc(1.0F, -1.0F),  fc(2.0F, 0.5F),  fc(-1.0F, 1.0F), fc(6.0F, -0.75F),
                               fc(-2.0F, 0.25F), fc(9.0F, -1.5F), fc(10.0F, 2.0F), fc(0.0F, 0.0F)};
        float_complex x[4] = {fc(1.0F, 1.0F), fc(-2.0F, 0.5F), fc(0.25F, -1.5F), fc(3.0F, 2.0F)};
        float_complex y[4] = {fc(0.5F, 0.0F), fc(-1.0F, 0.25F), fc(2.0F, -0.5F), fc(-0.75F, 1.0F)};
        float_complex expected[4];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 4, incy, 1.0e-5F, "no-transpose");
    }
}

static void test_cgbmv_conj_trans_negative_strides(void) {
    TEST_CASE("cblas_cgbmv: conjugate transpose handles negative strides");
    {
        int m = 4;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = -1;
        int incy = -1;
        float_complex alpha = fc(-1.25F, 0.5F);
        float_complex beta = fc(0.25F, -0.75F);
        float_complex a[9] = {fc(0.0F, 0.0F), fc(4.0F, -1.0F),  fc(5.0F, 0.5F),  fc(1.0F, 1.5F), fc(2.0F, -2.0F),
                              fc(6.0F, 1.0F), fc(-3.0F, 0.25F), fc(3.5F, -0.5F), fc(0.0F, 0.0F)};
        float_complex x[4] = {fc(2.0F, -1.0F), fc(-1.5F, 0.5F), fc(0.75F, 2.0F), fc(-0.25F, -3.0F)};
        float_complex y[3] = {fc(1.0F, -0.5F), fc(-2.0F, 1.0F), fc(0.25F, 0.75F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('C', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 3, incy, 1.0e-5F, "conj-transpose");
    }
}

static void test_cgbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_cgbmv: zero alpha only applies beta scaling");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 1;
        int incy = 1;
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex beta = fc(-0.5F, 0.25F);
        float_complex a[9] = {fc(0.0F, 0.0F), fc(4.0F, -1.0F),  fc(5.0F, 0.5F),  fc(1.0F, 1.5F), fc(2.0F, -2.0F),
                              fc(6.0F, 1.0F), fc(-3.0F, 0.25F), fc(3.5F, -0.5F), fc(0.0F, 0.0F)};
        float_complex x[3] = {fc(1.0F, 2.0F), fc(-2.0F, 0.5F), fc(0.25F, -0.75F)};
        float_complex y[3] = {fc(1.5F, -0.5F), fc(-1.0F, 2.0F), fc(0.75F, 1.25F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 3, incy, 1.0e-6F, "zero-alpha");
    }
}

static void test_cgbmv_row_major_flips_transpose_and_bands(void) {
    TEST_CASE("cblas_cgbmv: row-major matches flipped transpose and swapped bands");
    {
        int m = 3;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        float_complex alpha = fc(0.75F, -1.25F);
        float_complex beta = fc(-0.5F, 0.25F);
        float_complex a[16] = {fc(0.0F, 0.0F),   fc(0.0F, 0.0F),  fc(4.0F, -1.0F), fc(5.0F, 0.5F),
                               fc(0.0F, 0.0F),   fc(1.0F, 1.5F),  fc(2.0F, -2.0F), fc(6.0F, 1.0F),
                               fc(-3.0F, 0.25F), fc(3.5F, -0.5F), fc(7.0F, 2.0F),  fc(-1.0F, 0.75F),
                               fc(8.0F, -1.5F),  fc(9.0F, 0.25F), fc(10.0F, 1.0F), fc(0.0F, 0.0F)};
        float_complex x[4] = {fc(1.0F, -0.5F), fc(-2.0F, 1.5F), fc(0.25F, 2.0F), fc(3.0F, -1.0F)};
        float_complex y_col[3] = {fc(0.5F, 1.0F), fc(-1.0F, 0.25F), fc(2.0F, -0.75F)};
        float_complex y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, n, m, ku, kl, alpha, a, lda, x, incx, beta, y_col, incy);
        cblas_cgbmv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y_row, incy);

        assert_vector_close_f(y_row, y_col, 3, incy, 1.0e-5F, "row-major");
    }
}

static void test_cgbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_cgbmv: zero dimension quick return leaves y unchanged");
    {
        int m = 0;
        int n = 2;
        float_complex alpha = fc(1.25F, -0.5F);
        float_complex beta = fc(-0.25F, 0.75F);
        float_complex a[4] = {fc(NAN, -INFINITY), fc(3.0F, 1.0F), fc(4.0F, -2.0F), fc(INFINITY, NAN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, 1, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, original, 3, 0.0F), "zero-dimension y");
    }
}

static void test_cgbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_cgbmv: offset x/y windows and embedded band storage match expected result");
    {
        int m = 2;
        int n = 2;
        int kl = 1;
        int ku = 1;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        float_complex alpha = fc(-1.25F, 0.5F);
        float_complex beta = fc(0.25F, -0.25F);
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(40.0F, 1.0F), fc(3.0F, -1.0F), fc(4.0F, 2.0F),
                                       fc(41.0F, 2.0F), fc(-2.0F, 0.5F), fc(5.0F, -1.5F), fc(42.0F, 3.0F),
                                       fc(43.0F, 4.0F), fc(51.0F, 0.0F)};
        float_complex x_storage[5] = {fc(-9.0F, 1.0F), fc(2.0F, -1.0F), fc(8.0F, -3.0F), fc(-1.5F, 0.5F),
                                      fc(7.0F, 4.0F)};
        float_complex y_storage[5] = {fc(-7.0F, 2.0F), fc(1.0F, -3.0F), fc(5.0F, -4.0F), fc(-2.0F, 4.0F),
                                      fc(4.0F, 3.0F)};
        float_complex expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gbmv_expected_f('N', m, n, kl, ku, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                              &expected_storage[1], incy);

        cblas_cgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_f(&y_storage[1], &expected_storage[1], m, incy, 1.0e-5F, "offset window");
        assert_complex_close_f(a_storage[0], fc(50.0F, 0.0F), 1.0e-6F, "a guard before");
        assert_complex_close_f(a_storage[1], fc(40.0F, 1.0F), 1.0e-6F, "a pad 0");
        assert_complex_close_f(a_storage[4], fc(41.0F, 2.0F), 1.0e-6F, "a pad 1");
        assert_complex_close_f(a_storage[7], fc(42.0F, 3.0F), 1.0e-6F, "a pad 2");
        assert_complex_close_f(a_storage[8], fc(43.0F, 4.0F), 1.0e-6F, "a pad 3");
        assert_complex_close_f(a_storage[9], fc(51.0F, 0.0F), 1.0e-6F, "a guard after");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-6F, "x guard before");
        assert_complex_close_f(x_storage[4], fc(7.0F, 4.0F), 1.0e-6F, "x guard after");
        assert_complex_close_f(y_storage[0], fc(-7.0F, 2.0F), 1.0e-6F, "y guard before");
        assert_complex_close_f(y_storage[4], fc(4.0F, 3.0F), 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_cgbmv_no_transpose_banded_layout();
    test_cgbmv_conj_trans_negative_strides();
    test_cgbmv_zero_alpha_scales_y_only();
    test_cgbmv_row_major_flips_transpose_and_bands();
    test_cgbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_cgbmv_offset_windows_match_expected();
    print_test_summary("cgbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
