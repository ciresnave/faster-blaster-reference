#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex symmetric_banded_entry(const float_complex *a, int lda, int k, int upper, int row, int col) {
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

    return fc(0.0F, 0.0F);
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

static void apply_sbmv_expected_f(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        int y_index = y_start + (row * incy);
        int col_start = (row > k) ? (row - k) : 0;
        int col_end = ((row + k) < (n - 1)) ? (row + k) : (n - 1);
        float_complex sum = fc(0.0F, 0.0F);

        for (int col = col_start; col <= col_end; ++col) {
            sum += symmetric_banded_entry(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_csbmv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("CSBMV basic");
    TEST_CASE("cblas_csbmv: upper symmetric banded multiply is not Hermitian");
    {
        float_complex a[6] = {fc(0.0F, 0.0F),  fc(3.0F, 1.0F),  fc(1.0F, 2.0F),
                              fc(4.0F, -3.0F), fc(-2.0F, 1.5F), fc(5.0F, 2.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex y[3] = {fc(1.0F, 2.0F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F)};
        float_complex expected[3];
        float_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_sbmv_expected_f('U', 3, 1, fc(1.5F, -0.5F), a, 2, x, 1, fc(-0.25F, 0.75F), expected, 1);

        hermitian_like[0] =
            (fc(-0.25F, 0.75F) * hermitian_like[0]) + (fc(1.5F, -0.5F) * ((a[1] * x[0]) + (a[2] * x[1])));
        hermitian_like[1] = (fc(-0.25F, 0.75F) * hermitian_like[1]) +
                            (fc(1.5F, -0.5F) * ((conjf(a[2]) * x[0]) + (a[3] * x[1]) + (a[4] * x[2])));
        hermitian_like[2] =
            (fc(-0.25F, 0.75F) * hermitian_like[2]) + (fc(1.5F, -0.5F) * ((conjf(a[4]) * x[1]) + (a[5] * x[2])));

        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, fc(1.5F, -0.5F), a, 2, x, 1, fc(-0.25F, 0.75F), y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-5F, "upper");
        ASSERT_TRUE(fabsf(crealf(expected[1] - hermitian_like[1])) > 1.0e-4F ||
                        fabsf(cimagf(expected[1] - hermitian_like[1])) > 1.0e-4F,
                    "CSBMV must not conjugate mirrored band entries or zero the diagonal imaginary part");
    }
}

static void test_csbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_csbmv: lower symmetric banded multiply supports negative strides");
    {
        float_complex a[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F), fc(3.0F, 5.0F),
                              fc(-1.5F, 0.75F), fc(6.0F, 8.0F),  fc(0.0F, 0.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(1.0F, -3.0F), fc(2.0F, 4.0F), fc(-0.5F, 1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_f('L', 3, 1, fc(-0.5F, 1.25F), a, 2, x, -1, fc(0.5F, -0.25F), expected, -1);

        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, fc(-0.5F, 1.25F), a, 2, x, -1, fc(0.5F, -0.25F), y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_csbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_csbmv: row-major matches flipped uplo");
    {
        float_complex x[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex y_col[3] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F)};
        float_complex y_row[3];
        float_complex a_lower[6] = {fc(2.0F, 7.0F),  fc(1.0F, 0.5F), fc(4.0F, -6.0F),
                                    fc(-1.0F, 2.0F), fc(5.0F, 9.0F), fc(0.0F, 0.0F)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, fc(1.0F, 0.25F), a_lower, 2, x, 1, fc(0.0F, 0.0F), y_col, 1);
        cblas_csbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, fc(1.0F, 0.25F), a_lower, 2, x, 1, fc(0.0F, 0.0F), y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_csbmv_zero_alpha_leaves_beta_scaled_y(void) {
    TEST_CASE("cblas_csbmv: zero alpha leaves only beta-scaled y");
    {
        float_complex a[4] = {fc(0.0F, 0.0F), fc(1.0F, 2.0F), fc(-3.0F, 0.5F), fc(4.0F, -1.0F)};
        float_complex x[2] = {fc(2.0F, 1.0F), fc(-1.0F, 3.0F)};
        float_complex y[2] = {fc(-0.5F, 2.0F), fc(1.5F, -1.0F)};
        float_complex expected[2];

        memcpy(expected, y, sizeof(y));
        expected[0] *= fc(0.25F, -0.5F);
        expected[1] *= fc(0.25F, -0.5F);

        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 1, fc(0.0F, 0.0F), a, 2, x, 1, fc(0.25F, -0.5F), y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_csbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_csbmv: zero dimension quick return leaves y unchanged");
    {
        float_complex alpha = fc(1.25F, -0.5F);
        float_complex beta = fc(-0.25F, 0.75F);
        float_complex a[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, original, 3, 0.0F), "zero-dimension y");
    }
}

static void test_csbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_csbmv: offset x/y and embedded band window match expected result");
    {
        int n = 2;
        int k = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        float_complex alpha = fc(-1.25F, 0.5F);
        float_complex beta = fc(0.25F, -0.25F);
        float_complex a_storage[8] = {fc(50.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F),  fc(4.0F, 1.0F),
                                      fc(51.0F, 0.0F), fc(1.0F, 2.0F), fc(3.0F, -1.5F), fc(52.0F, 0.0F)};
        float_complex x_storage[5] = {fc(-9.0F, 1.0F), fc(2.0F, -1.0F), fc(8.0F, -3.0F), fc(-1.5F, 0.5F),
                                      fc(7.0F, 4.0F)};
        float_complex y_storage[5] = {fc(-7.0F, 2.0F), fc(1.0F, -3.0F), fc(5.0F, -4.0F), fc(-2.0F, 4.0F),
                                      fc(4.0F, 3.0F)};
        float_complex expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_sbmv_expected_f('U', n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1],
                              incy);

        cblas_csbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_f(&y_storage[1], &expected_storage[1], n, incy, 1.0e-5F, "offset window");
        assert_complex_close_f(a_storage[0], fc(50.0F, 0.0F), 1.0e-6F, "a guard before");
        assert_complex_close_f(a_storage[7], fc(52.0F, 0.0F), 1.0e-6F, "a guard after");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-6F, "x guard before");
        assert_complex_close_f(x_storage[4], fc(7.0F, 4.0F), 1.0e-6F, "x guard after");
        assert_complex_close_f(y_storage[0], fc(-7.0F, 2.0F), 1.0e-6F, "y guard before");
        assert_complex_close_f(y_storage[4], fc(4.0F, 3.0F), 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_csbmv_upper_is_symmetric_not_hermitian();
    test_csbmv_lower_negative_strides();
    test_csbmv_row_major_flips_uplo();
    test_csbmv_zero_alpha_leaves_beta_scaled_y();
    test_csbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_csbmv_offset_windows_match_expected();
    print_test_summary("csbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
