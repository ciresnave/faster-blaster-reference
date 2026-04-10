#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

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

static void assert_stored_triangle_close_f(const float_complex *actual, const float_complex *expected, int n, int lda,
                                           int lower, float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s A[%d,%d]", prefix, row, col);
            assert_complex_close_f(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void apply_syr2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (col * lda)] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                                    (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
        }
    }
}

static void test_csyr2_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("CSYR2 basic");
    TEST_CASE("cblas_csyr2: upper update is symmetric, not Hermitian");
    {
        float_complex a[9] = {fc(1.0F, 0.5F),   fc(50.0F, 50.0F), fc(51.0F, 51.0F), fc(2.0F, -1.0F), fc(3.0F, 1.25F),
                              fc(52.0F, 52.0F), fc(-4.0F, 2.0F),  fc(0.75F, -0.5F), fc(5.0F, -2.0F)};
        float_complex expected[9];
        float_complex hermitian_like[9];
        float_complex x[3] = {fc(1.0F, 2.0F), fc(-0.5F, 3.0F), fc(2.5F, -1.0F)};
        float_complex y[3] = {fc(-1.5F, 0.5F), fc(2.0F, -0.25F), fc(0.75F, 1.5F)};

        memcpy(expected, a, sizeof(a));
        memcpy(hermitian_like, a, sizeof(a));
        apply_syr2_expected_f('U', 3, fc(0.75F, -0.5F), x, 1, y, 1, expected, 3);

        hermitian_like[0 + (0 * 3)] +=
            (fc(0.75F, -0.5F) * x[0] * conjf(y[0])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[0]));
        hermitian_like[0 + (1 * 3)] +=
            (fc(0.75F, -0.5F) * x[0] * conjf(y[1])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[1]));
        hermitian_like[1 + (1 * 3)] +=
            (fc(0.75F, -0.5F) * x[1] * conjf(y[1])) + (fc(0.75F, -0.5F) * y[1] * conjf(x[1]));
        hermitian_like[0 + (2 * 3)] +=
            (fc(0.75F, -0.5F) * x[0] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[0] * conjf(x[2]));
        hermitian_like[1 + (2 * 3)] +=
            (fc(0.75F, -0.5F) * x[1] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[1] * conjf(x[2]));
        hermitian_like[2 + (2 * 3)] +=
            (fc(0.75F, -0.5F) * x[2] * conjf(y[2])) + (fc(0.75F, -0.5F) * y[2] * conjf(x[2]));

        cblas_csyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(0.75F, -0.5F), x, 1, y, 1, a, 3);

        assert_stored_triangle_close_f(a, expected, 3, 3, 0, 1.0e-5F, "upper symmetric");
        ASSERT_TRUE(fabsf(crealf(expected[0 + (1 * 3)] - hermitian_like[0 + (1 * 3)])) > 1.0e-4F ||
                        fabsf(cimagf(expected[0 + (1 * 3)] - hermitian_like[0 + (1 * 3)])) > 1.0e-4F,
                    "CSYR2 must not conjugate mirrored factors");
    }
}

static void test_csyr2_lower_negative_strides(void) {
    TEST_CASE("cblas_csyr2: lower update supports negative strides");
    {
        float_complex a[9] = {fc(2.0F, -1.0F),  fc(1.0F, 3.0F),   fc(-2.0F, 1.0F),  fc(60.0F, 60.0F), fc(4.0F, 0.5F),
                              fc(0.25F, -2.0F), fc(61.0F, 61.0F), fc(62.0F, 62.0F), fc(6.0F, 1.5F)};
        float_complex expected[9];
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.25F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(-0.5F, 1.5F), fc(2.25F, -1.0F), fc(0.75F, 0.5F)};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_f('L', 3, fc(-1.0F, 0.5F), x, -1, y, -1, expected, 3);

        cblas_csyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(-1.0F, 0.5F), x, -1, y, -1, a, 3);
        assert_stored_triangle_close_f(a, expected, 3, 3, 1, 1.0e-5F, "lower neg stride");
    }
}

static void test_csyr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_csyr2: row-major matches flipped uplo");
    {
        float_complex a_col[9] = {fc(2.0F, 1.0F), fc(1.5F, -0.25F), fc(-1.0F, 2.0F),  fc(70.0F, 70.0F), fc(3.0F, -1.5F),
                                  fc(0.5F, 1.0F), fc(71.0F, 71.0F), fc(72.0F, 72.0F), fc(4.0F, 0.75F)};
        float_complex a_row[9];
        float_complex x[3] = {fc(0.5F, 1.0F), fc(-1.5F, 2.0F), fc(3.0F, -0.5F)};
        float_complex y[3] = {fc(-2.0F, 0.75F), fc(1.25F, -1.5F), fc(0.5F, 2.5F)};

        memcpy(a_row, a_col, sizeof(a_col));
        cblas_csyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(1.25F, -0.75F), x, 1, y, 1, a_col, 3);
        cblas_csyr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, fc(1.25F, -0.75F), x, 1, y, 1, a_row, 3);
        assert_stored_triangle_close_f(a_row, a_col, 3, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_csyr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_csyr2: zero alpha leaves matrix unchanged");
    {
        float_complex a[4] = {fc(1.0F, 2.0F), fc(80.0F, 80.0F), fc(-3.0F, 0.5F), fc(4.0F, -1.0F)};
        float_complex original[4];
        float_complex x[2] = {fc(2.0F, 1.0F), fc(-1.0F, 3.0F)};
        float_complex y[2] = {fc(-0.5F, 2.0F), fc(1.5F, -1.0F)};

        memcpy(original, a, sizeof(a));
        cblas_csyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, fc(0.0F, 0.0F), x, 1, y, 1, a, 2);
        assert_stored_triangle_close_f(a, original, 2, 2, 0, 1.0e-6F, "zero alpha");
    }
}

int main(void) {
    srand(42);
    test_csyr2_upper_is_symmetric_not_hermitian();
    test_csyr2_lower_negative_strides();
    test_csyr2_row_major_flips_uplo();
    test_csyr2_zero_alpha_noop();
    print_test_summary("csyr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
