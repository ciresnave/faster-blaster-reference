#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void assert_complex_ieee_equal_f(float_complex actual, float_complex expected, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_float(actual, expected, 0.0F), label);
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }
    return ((col * n) - ((col * (col - 1)) / 2)) + (row - col);
}

static float_complex hermitian_packed_entry(const float_complex *ap, int upper, int n, int row, int col) {
    if (row == col) {
        if (upper) {
            return fc(crealf(ap[packed_index(1, n, row, col)]), 0.0F);
        }
        return fc(crealf(ap[packed_index(0, n, row, col)]), 0.0F);
    }

    if (row < col) {
        int upper_index = packed_index(1, n, row, col);
        int lower_index = packed_index(0, n, col, row);
        return upper ? ap[upper_index] : conjf(ap[lower_index]);
    }

    {
        int upper_index = packed_index(1, n, col, row);
        int lower_index = packed_index(0, n, row, col);
        return upper ? conjf(ap[upper_index]) : ap[lower_index];
    }
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_vector_close_f(const float_complex *actual, const float_complex *expected, int n, int incy,
                                  float tol, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_f(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_hpmv_expected_f(char uplo, int n, float_complex alpha, const float_complex *ap,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += hermitian_packed_entry(ap, upper, n, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_chpmv_upper_diagonal_imag_ignored(void) {
    TEST_SUITE("CHPMV basic");
    TEST_CASE("cblas_chpmv: upper packed multiply ignores imaginary diagonal storage");
    {
        float_complex ap[6] = {fc(3.0F, 9.0F),  fc(1.0F, 2.0F),   fc(4.0F, -8.0F),
                               fc(-2.0F, 1.5F), fc(0.5F, -0.25F), fc(5.0F, 7.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex y[3] = {fc(1.0F, 2.0F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hpmv_expected_f('U', 3, fc(1.5F, -0.5F), ap, x, 1, fc(-0.25F, 0.75F), expected, 1);

        cblas_chpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(1.5F, -0.5F), ap, x, 1, fc(-0.25F, 0.75F), y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-5F, "upper");
    }
}

static void test_chpmv_lower_negative_strides(void) {
    TEST_CASE("cblas_chpmv: lower packed multiply supports negative strides");
    {
        float_complex ap[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F),  fc(3.0F, 5.0F),
                               fc(-1.5F, 0.75F), fc(0.25F, -1.0F), fc(6.0F, 8.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(1.0F, -3.0F), fc(2.0F, 4.0F), fc(-0.5F, 1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hpmv_expected_f('L', 3, fc(-0.5F, 1.25F), ap, x, -1, fc(0.5F, -0.25F), expected, -1);

        cblas_chpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(-0.5F, 1.25F), ap, x, -1, fc(0.5F, -0.25F), y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_chpmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_chpmv: row-major matches flipped packed triangle");
    {
        float_complex x[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex y_col[3] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F)};
        float_complex y_row[3];
        float_complex ap_lower[6] = {fc(2.0F, 7.0F),  fc(1.0F, 0.5F),   fc(4.0F, -6.0F),
                                     fc(-1.0F, 2.0F), fc(3.0F, -0.25F), fc(5.0F, 9.0F)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_chpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(1.0F, 0.25F), ap_lower, x, 1, fc(0.0F, 0.0F), y_col, 1);
        cblas_chpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, fc(1.0F, 0.25F), ap_lower, x, 1, fc(0.0F, 0.0F), y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_chpmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_chpmv: zero dimension quick return leaves y unchanged");
    {
        float_complex alpha = fc(1.5F, -0.5F);
        float_complex beta = fc(-0.25F, 0.75F);
        float_complex ap[1] = {fc(INFINITY, NAN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_chpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, ap, x, 1, beta, y, 1);
        assert_complex_ieee_equal_f(y[0], fc(NAN, -0.0F), "zero-dimension y[0]");
        assert_complex_ieee_equal_f(y[1], fc(INFINITY, -INFINITY), "zero-dimension y[1]");
        assert_complex_ieee_equal_f(y[2], fc(FLT_TRUE_MIN, -FLT_TRUE_MIN), "zero-dimension y[2]");
    }
}

static void test_chpmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_chpmv: offset x/y and packed Hermitian window match expected result");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        float_complex alpha = fc(-0.5F, 1.25F);
        float_complex beta = fc(0.5F, -0.25F);
        float_complex ap_storage[5] = {fc(50.0F, 0.0F), fc(2.0F, 4.0F), fc(1.0F, -2.0F), fc(3.0F, 5.0F),
                                       fc(51.0F, 0.0F)};
        float_complex x_storage[5] = {fc(-9.0F, 1.0F), fc(3.0F, -1.0F), fc(8.0F, -3.0F), fc(-2.0F, 0.5F),
                                      fc(7.0F, 4.0F)};
        float_complex y_storage[5] = {fc(-7.0F, 2.0F), fc(1.0F, -3.0F), fc(5.0F, -4.0F), fc(2.0F, 4.0F),
                                      fc(4.0F, 3.0F)};
        float_complex expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_hpmv_expected_f('U', n, alpha, &ap_storage[1], &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_chpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, alpha, &ap_storage[1], &x_storage[1], incx, beta, &y_storage[1],
                    incy);

        assert_vector_close_f(&y_storage[1], &expected_storage[1], n, incy, 1.0e-5F, "offset window");
        assert_complex_close_f(ap_storage[0], fc(50.0F, 0.0F), 1.0e-5F, "ap guard before");
        assert_complex_close_f(ap_storage[4], fc(51.0F, 0.0F), 1.0e-5F, "ap guard after");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-5F, "x guard before");
        assert_complex_close_f(x_storage[4], fc(7.0F, 4.0F), 1.0e-5F, "x guard after");
        assert_complex_close_f(y_storage[0], fc(-7.0F, 2.0F), 1.0e-5F, "y guard before");
        assert_complex_close_f(y_storage[4], fc(4.0F, 3.0F), 1.0e-5F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_chpmv_upper_diagonal_imag_ignored();
    test_chpmv_lower_negative_strides();
    test_chpmv_row_major_flips_uplo();
    test_chpmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_chpmv_offset_windows_match_expected();
    print_test_summary("chpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
