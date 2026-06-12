#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

extern void cblas_cspr2(int layout, int uplo, int n, float_complex alpha, const float_complex *x, int incx,
                        const float_complex *y, int incy, float_complex *ap);

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_packed_close_f(const float_complex *actual, const float_complex *expected, int count, float tol,
                                  const char *prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, index);
        assert_complex_close_f(actual[index], expected[index], tol, label);
    }
}

static void apply_spr2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *ap) {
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

static void test_cspr2_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("CSPR2 basic");
    TEST_CASE("cblas_cspr2: upper packed update is symmetric, not Hermitian");
    {
        float_complex ap[6] = {fc(1.0F, 0.5F),  fc(2.0F, -1.0F),  fc(3.0F, 1.25F),
                               fc(-4.0F, 2.0F), fc(0.75F, -0.5F), fc(5.0F, -2.0F)};
        float_complex expected[6];
        float_complex hermitian_like[6];
        float_complex x[3] = {fc(1.0F, 2.0F), fc(-0.5F, 3.0F), fc(2.5F, -1.0F)};
        float_complex y[3] = {fc(-1.5F, 0.5F), fc(2.0F, -0.25F), fc(0.75F, 1.5F)};

        memcpy(expected, ap, sizeof(ap));
        memcpy(hermitian_like, ap, sizeof(ap));
        apply_spr2_expected_f('U', 3, fc(0.75F, -0.5F), x, 1, y, 1, expected);

        hermitian_like[0] += (fc(0.75F, -0.5F) * x[0] * conjf(y[0])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[0]));
        hermitian_like[1] += (fc(0.75F, -0.5F) * x[0] * conjf(y[1])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[1]));
        hermitian_like[2] += (fc(0.75F, -0.5F) * x[1] * conjf(y[1])) + (fc(0.75F, -0.5F) * y[1] * conjf(x[1]));
        hermitian_like[3] += (fc(0.75F, -0.5F) * x[0] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[2]));
        hermitian_like[4] += (fc(0.75F, -0.5F) * x[1] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[1] * conjf(x[2]));
        hermitian_like[5] += (fc(0.75F, -0.5F) * x[2] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[2] * conjf(x[2]));

        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(0.75F, -0.5F), x, 1, y, 1, ap);

        assert_packed_close_f(ap, expected, 6, 1.0e-5F, "upper packed");
        ASSERT_TRUE(fabsf(crealf(expected[1] - hermitian_like[1])) > 1.0e-4F ||
                        fabsf(cimagf(expected[1] - hermitian_like[1])) > 1.0e-4F,
                    "CSPR2 must not conjugate mirrored factors or alpha");
    }
}

static void test_cspr2_lower_negative_strides(void) {
    TEST_CASE("cblas_cspr2: lower packed update supports negative strides");
    {
        float_complex ap[6] = {fc(2.0F, -1.0F), fc(1.0F, 3.0F),   fc(-2.0F, 1.0F),
                               fc(4.0F, 0.5F),  fc(0.25F, -2.0F), fc(6.0F, 1.5F)};
        float_complex expected[6];
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.25F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(-0.5F, 1.5F), fc(2.25F, -1.0F), fc(0.75F, 0.5F)};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_f('L', 3, fc(-1.0F, 0.5F), x, -1, y, -1, expected);

        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(-1.0F, 0.5F), x, -1, y, -1, ap);
        assert_packed_close_f(ap, expected, 6, 1.0e-5F, "lower neg stride");
    }
}

static void test_cspr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_cspr2: row-major packed update matches flipped uplo");
    {
        float_complex ap_col[6] = {fc(2.0F, 1.0F),  fc(1.5F, -0.25F), fc(3.0F, -1.5F),
                                   fc(-1.0F, 2.0F), fc(0.5F, 1.0F),   fc(4.0F, 0.75F)};
        float_complex ap_row[6];
        float_complex x[3] = {fc(0.5F, 1.0F), fc(-1.5F, 2.0F), fc(3.0F, -0.5F)};
        float_complex y[3] = {fc(-2.0F, 0.75F), fc(1.25F, -1.5F), fc(0.5F, 2.5F)};

        memcpy(ap_row, ap_col, sizeof(ap_col));
        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(1.25F, -0.75F), x, 1, y, 1, ap_col);
        cblas_cspr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, fc(1.25F, -0.75F), x, 1, y, 1, ap_row);
        assert_packed_close_f(ap_row, ap_col, 6, 1.0e-5F, "row-major flip");
    }
}

static void test_cspr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_cspr2: zero alpha leaves packed matrix unchanged");
    {
        float_complex ap[3] = {fc(1.0F, 2.0F), fc(-3.0F, 0.5F), fc(4.0F, -1.0F)};
        float_complex original[3];
        float_complex x[2] = {fc(2.0F, 1.0F), fc(-1.0F, 3.0F)};
        float_complex y[2] = {fc(-0.5F, 2.0F), fc(1.5F, -1.0F)};

        memcpy(original, ap, sizeof(ap));
        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, fc(0.0F, 0.0F), x, 1, y, 1, ap);
        assert_packed_close_f(ap, original, 3, 1.0e-6F, "zero alpha");
    }
}

static void test_cspr2_zero_dimension_noop(void) {
    TEST_CASE("cblas_cspr2: zero dimension leaves packed matrix unchanged");
    {
        float_complex ap[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[2] = {fc(-INFINITY, NAN), fc(NAN, INFINITY)};

        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, fc(0.75F, -0.5F), x, 1, y, 1, ap);
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, original, 3, 0.0F), "zero-dimension");
    }
}

static void test_cspr2_offset_subset_windows(void) {
    TEST_CASE("cblas_cspr2: offset subset uses only embedded x/y windows and packed window");
    {
        float_complex ap_storage[8] = {fc(90.0F, 0.0F), fc(1.0F, 0.5F),   fc(2.0F, -1.0F), fc(3.0F, 1.25F),
                                       fc(-4.0F, 2.0F), fc(0.75F, -0.5F), fc(5.0F, -2.0F), fc(80.0F, 0.0F)};
        float_complex expected_storage[8];
        float_complex x_storage[7] = {fc(95.0F, 0.0F), fc(1.0F, 2.0F),  fc(85.0F, 0.0F), fc(-0.5F, 3.0F),
                                      fc(75.0F, 0.0F), fc(2.5F, -1.0F), fc(65.0F, 0.0F)};
        float_complex y_storage[7] = {fc(96.0F, 0.0F), fc(-1.5F, 0.5F), fc(86.0F, 0.0F), fc(2.0F, -0.25F),
                                      fc(76.0F, 0.0F), fc(0.75F, 1.5F), fc(66.0F, 0.0F)};

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_spr2_expected_f('U', 3, fc(0.75F, -0.5F), &x_storage[1], 2, &y_storage[1], 2, &expected_storage[1]);

        cblas_cspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(0.75F, -0.5F), &x_storage[1], 2, &y_storage[1], 2,
                    &ap_storage[1]);
        assert_packed_close_f(&ap_storage[1], &expected_storage[1], 6, 1.0e-5F, "offset-subset");
        assert_complex_close_f(ap_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard ap[0]");
        assert_complex_close_f(ap_storage[7], expected_storage[7], 1.0e-6F, "offset-subset guard ap[7]");
    }
}

int main(void) {
    srand(42);
    test_cspr2_upper_is_symmetric_not_hermitian();
    test_cspr2_lower_negative_strides();
    test_cspr2_row_major_flips_uplo();
    test_cspr2_zero_alpha_noop();
    test_cspr2_zero_dimension_noop();
    test_cspr2_offset_subset_windows();
    print_test_summary("cspr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
