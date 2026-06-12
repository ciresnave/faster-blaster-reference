#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }

    return (col * n) - ((col * (col - 1)) / 2) + (row - col);
}

static float_complex symmetric_packed_entry(const float_complex *ap, int upper, int n, int row, int col) {
    int low = (row < col) ? row : col;
    int high = (row > col) ? row : col;

    if (upper) {
        return ap[packed_index(1, n, low, high)];
    }

    return ap[(low * n) - ((low * (low - 1)) / 2) + (high - low)];
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_complex_ieee_equal_f(float_complex actual, float_complex expected, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_float(actual, expected, 0.0F), label);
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

static void apply_spmv_expected_f(char uplo, int n, float_complex alpha, const float_complex *ap,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry(ap, upper, n, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_cspmv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("CSPMV basic");
    TEST_CASE("cblas_cspmv: upper packed multiply is symmetric, not Hermitian");
    {
        float_complex ap[6] = {fc(3.0F, 1.0F),  fc(1.0F, 2.0F),   fc(4.0F, -3.0F),
                               fc(-2.0F, 1.5F), fc(0.5F, -0.25F), fc(5.0F, 2.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex y[3] = {fc(1.0F, 2.0F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F)};
        float_complex expected[3];
        float_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_spmv_expected_f('U', 3, fc(1.5F, -0.5F), ap, x, 1, fc(-0.25F, 0.75F), expected, 1);

        hermitian_like[0] = (fc(-0.25F, 0.75F) * hermitian_like[0]) +
                            (fc(1.5F, -0.5F) * ((ap[0] * x[0]) + (ap[1] * x[1]) + (ap[3] * x[2])));
        hermitian_like[1] = (fc(-0.25F, 0.75F) * hermitian_like[1]) +
                            (fc(1.5F, -0.5F) * ((conjf(ap[1]) * x[0]) + (ap[2] * x[1]) + (ap[4] * x[2])));
        hermitian_like[2] = (fc(-0.25F, 0.75F) * hermitian_like[2]) +
                            (fc(1.5F, -0.5F) * ((conjf(ap[3]) * x[0]) + (conjf(ap[4]) * x[1]) + (ap[5] * x[2])));

        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(1.5F, -0.5F), ap, x, 1, fc(-0.25F, 0.75F), y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-5F, "upper");
        ASSERT_TRUE(fabsf(crealf(expected[1] - hermitian_like[1])) > 1.0e-4F ||
                        fabsf(cimagf(expected[1] - hermitian_like[1])) > 1.0e-4F,
                    "CSPMV must not conjugate mirrored packed entries");
    }
}

static void test_cspmv_lower_negative_strides(void) {
    TEST_CASE("cblas_cspmv: lower packed multiply supports negative strides");
    {
        float_complex ap[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F),  fc(3.0F, 5.0F),
                               fc(-1.5F, 0.75F), fc(0.25F, -1.0F), fc(6.0F, 8.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(1.0F, -3.0F), fc(2.0F, 4.0F), fc(-0.5F, 1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_f('L', 3, fc(-0.5F, 1.25F), ap, x, -1, fc(0.5F, -0.25F), expected, -1);

        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(-0.5F, 1.25F), ap, x, -1, fc(0.5F, -0.25F), y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_cspmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_cspmv: row-major matches flipped packed triangle");
    {
        float_complex x[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex y_col[3] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F)};
        float_complex y_row[3];
        float_complex ap_lower[6] = {fc(2.0F, 7.0F),  fc(1.0F, 0.5F),   fc(4.0F, -6.0F),
                                     fc(-1.0F, 2.0F), fc(3.0F, -0.25F), fc(5.0F, 9.0F)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(1.0F, 0.25F), ap_lower, x, 1, fc(0.0F, 0.0F), y_col, 1);
        cblas_cspmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, fc(1.0F, 0.25F), ap_lower, x, 1, fc(0.0F, 0.0F), y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_cspmv_zero_alpha_leaves_beta_scaled_y(void) {
    TEST_CASE("cblas_cspmv: zero alpha leaves only beta-scaled y");
    {
        float_complex ap[3] = {fc(1.0F, 2.0F), fc(-3.0F, 0.5F), fc(4.0F, -1.0F)};
        float_complex x[2] = {fc(2.0F, 1.0F), fc(-1.0F, 3.0F)};
        float_complex y[2] = {fc(-0.5F, 2.0F), fc(1.5F, -1.0F)};
        float_complex expected[2];

        memcpy(expected, y, sizeof(y));
        expected[0] *= fc(0.25F, -0.5F);
        expected[1] *= fc(0.25F, -0.5F);

        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, fc(0.0F, 0.0F), ap, x, 1, fc(0.25F, -0.5F), y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_cspmv_zero_dimension_noop(void) {
    TEST_CASE("cblas_cspmv: zero dimension quick return leaves y unchanged");
    {
        float_complex ap[3] = {fc(INFINITY, NAN), fc(NAN, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, fc(1.5F, -0.5F), ap, x, 1, fc(-0.25F, 0.75F), y, 1);
        assert_complex_ieee_equal_f(y[0], fc(NAN, -0.0F), "zero-dimension y[0]");
        assert_complex_ieee_equal_f(y[1], fc(INFINITY, -INFINITY), "zero-dimension y[1]");
        assert_complex_ieee_equal_f(y[2], fc(FLT_TRUE_MIN, -FLT_TRUE_MIN), "zero-dimension y[2]");
    }
}

static void test_cspmv_offset_subset_windows(void) {
    TEST_CASE("cblas_cspmv: offset subset uses only embedded packed, x, and y windows");
    {
        float_complex ap_storage[8] = {fc(90.0F, 0.0F), fc(3.0F, 1.0F),   fc(1.0F, 2.0F), fc(4.0F, -3.0F),
                                       fc(-2.0F, 1.5F), fc(0.5F, -0.25F), fc(5.0F, 2.0F), fc(80.0F, 0.0F)};
        float_complex x_storage[7] = {fc(95.0F, 0.0F), fc(1.0F, -1.0F),  fc(85.0F, 0.0F), fc(2.0F, 0.5F),
                                      fc(75.0F, 0.0F), fc(-0.25F, 3.0F), fc(65.0F, 0.0F)};
        float_complex y_storage[7] = {fc(50.0F, 0.0F), fc(1.0F, 2.0F),  fc(40.0F, 0.0F), fc(-2.0F, 1.0F),
                                      fc(30.0F, 0.0F), fc(0.5F, -1.5F), fc(20.0F, 0.0F)};
        float_complex expected_storage[7];
        float_complex original_ap_storage[8];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        memcpy(original_ap_storage, ap_storage, sizeof(ap_storage));
        apply_spmv_expected_f('U', 3, fc(1.5F, -0.5F), &ap_storage[1], &x_storage[1], 2, fc(-0.25F, 0.75F),
                              &expected_storage[1], 2);

        cblas_cspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(1.5F, -0.5F), &ap_storage[1], &x_storage[1], 2,
                    fc(-0.25F, 0.75F), &y_storage[1], 2);
        assert_vector_close_f(&y_storage[1], &expected_storage[1], 3, 2, 1.0e-5F, "offset-subset");
        assert_complex_close_f(ap_storage[0], original_ap_storage[0], 1.0e-6F, "offset-subset guard ap[0]");
        assert_complex_close_f(ap_storage[7], original_ap_storage[7], 1.0e-6F, "offset-subset guard ap[7]");
        assert_complex_close_f(y_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard y[0]");
        assert_complex_close_f(y_storage[2], expected_storage[2], 1.0e-6F, "offset-subset guard y[2]");
        assert_complex_close_f(y_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard y[4]");
        assert_complex_close_f(y_storage[6], expected_storage[6], 1.0e-6F, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_cspmv_upper_is_symmetric_not_hermitian();
    test_cspmv_lower_negative_strides();
    test_cspmv_row_major_flips_uplo();
    test_cspmv_zero_alpha_leaves_beta_scaled_y();
    test_cspmv_zero_dimension_noop();
    test_cspmv_offset_subset_windows();
    print_test_summary("cspmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
