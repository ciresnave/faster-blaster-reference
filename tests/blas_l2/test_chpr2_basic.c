#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return (col * (col + 1)) / 2 + row;
    }
    return col * n - (col * (col - 1)) / 2 + (row - col);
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
    for (int i = 0; i < count; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, i);
        assert_complex_close_f(actual[i], expected[i], tol, label);
    }
}

static void apply_hpr2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *ap) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int x_col_index = x_start + col * incx;
        int y_col_index = y_start + col * incy;
        int row_begin = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);
        int x_row_index = x_start + row_begin * incx;
        int y_row_index = y_start + row_begin * incy;
        float_complex x_col = x[x_col_index];
        float_complex y_col = y[y_col_index];

        for (int row = row_begin; row <= row_end; ++row) {
            int index = packed_index(upper, n, row, col);
            float_complex update = alpha * x[x_row_index] * conjf(y_col) + conjf(alpha) * y[y_row_index] * conjf(x_col);

            if (row == col) {
                ap[index] = fc(crealf(ap[index]) + crealf(update), 0.0f);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
            y_row_index += incy;
        }
    }
}

static void apply_wrong_hpr2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                        const float_complex *y, int incy, float_complex *ap) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int x_col_index = x_start + col * incx;
        int y_col_index = y_start + col * incy;
        int row_begin = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);
        int x_row_index = x_start + row_begin * incx;
        int y_row_index = y_start + row_begin * incy;
        float_complex x_col = x[x_col_index];
        float_complex y_col = y[y_col_index];

        for (int row = row_begin; row <= row_end; ++row) {
            int index = packed_index(upper, n, row, col);
            float_complex update = alpha * x_col * y[y_row_index] + conjf(alpha) * y_col * x[x_row_index];

            if (row == col) {
                ap[index] = fc(crealf(ap[index]) + crealf(update), 0.0f);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
            y_row_index += incy;
        }
    }
}

static void test_chpr2_upper_conjugation_and_diagonal(void) {
    TEST_SUITE("CHPR2 basic");
    TEST_CASE("cblas_chpr2: upper packed update uses Hermitian conjugation");
    {
        float_complex alpha = fc(1.0f, 2.0f);
        float_complex x[2] = {fc(1.0f, -1.0f), fc(2.0f, 0.5f)};
        float_complex y[2] = {fc(-0.5f, 1.0f), fc(3.0f, -2.0f)};
        float_complex ap[3] = {fc(2.0f, 5.0f), fc(8.0f, 3.0f), fc(6.0f, -7.0f)};
        float_complex expected[3];
        float_complex wrong_expected[3];

        memcpy(expected, ap, sizeof(ap));
        memcpy(wrong_expected, ap, sizeof(ap));
        apply_hpr2_expected_f('U', 2, alpha, x, 1, y, 1, expected);
        apply_wrong_hpr2_expected_f('U', 2, alpha, x, 1, y, 1, wrong_expected);

        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_packed_close_f(ap, expected, 3, 1.0e-5f, "upper");
        ASSERT_EQ_FLT(cimagf(ap[0]), 0.0f, 1.0e-6f, "diag 0 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap[2]), 0.0f, 1.0e-6f, "diag 1 imag cleared");
        ASSERT_TRUE(fabsf(crealf(expected[1]) - crealf(wrong_expected[1])) > 1.0e-4f ||
                        fabsf(cimagf(expected[1]) - cimagf(wrong_expected[1])) > 1.0e-4f,
                    "Hermitian conjugation changes packed off-diagonal result");
    }
}

static void test_chpr2_lower_negative_stride(void) {
    TEST_CASE("cblas_chpr2: lower packed update supports negative strides");
    {
        float_complex alpha = fc(-0.75f, 0.5f);
        float_complex x[3] = {fc(2.0f, -1.0f), fc(-1.0f, 0.25f), fc(0.5f, 1.5f)};
        float_complex y[3] = {fc(1.5f, 0.5f), fc(-2.0f, -1.0f), fc(3.0f, 0.25f)};
        float_complex ap[6] = {fc(1.0f, 3.0f),  fc(2.0f, -1.0f), fc(4.0f, 5.0f),
                               fc(-3.0f, 2.0f), fc(6.0f, -4.0f), fc(5.0f, -6.0f)};
        float_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_f('L', 3, alpha, x, -1, y, -1, expected);

        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, ap);

        assert_packed_close_f(ap, expected, 6, 1.0e-5f, "lower neg stride");
        ASSERT_EQ_FLT(cimagf(ap[packed_index(0, 3, 0, 0)]), 0.0f, 1.0e-6f, "lower diag 0 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap[packed_index(0, 3, 1, 1)]), 0.0f, 1.0e-6f, "lower diag 1 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap[packed_index(0, 3, 2, 2)]), 0.0f, 1.0e-6f, "lower diag 2 imag cleared");
    }
}

static void test_chpr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_chpr2: zero alpha is a no-op");
    {
        float_complex alpha = fc(0.0f, 0.0f);
        float_complex x[2] = {fc(1.0f, 2.0f), fc(3.0f, 4.0f)};
        float_complex y[2] = {fc(-1.0f, 1.0f), fc(2.0f, -2.0f)};
        float_complex ap[3] = {fc(1.0f, 2.0f), fc(3.0f, 4.0f), fc(7.0f, 8.0f)};
        float_complex expected[3];

        memcpy(expected, ap, sizeof(ap));
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);
        assert_packed_close_f(ap, expected, 3, 0.0f, "zero alpha");
    }
}

static void test_chpr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_chpr2: row-major packed update matches flipped uplo");
    {
        float_complex alpha = fc(1.25F, -0.75F);
        float_complex x[3] = {fc(1.0F, -2.0F), fc(0.5F, 1.5F), fc(-3.0F, 0.25F)};
        float_complex y[3] = {fc(-0.5F, 1.0F), fc(2.0F, -1.5F), fc(0.75F, 2.5F)};
        float_complex ap_col[6] = {fc(1.0F, 4.0F),  fc(-2.0F, 1.0F), fc(5.0F, -3.0F),
                                   fc(0.5F, -2.5F), fc(3.0F, 6.0F),  fc(-1.0F, 5.0F)};
        float_complex ap_row[6];

        memcpy(ap_row, ap_col, sizeof(ap_col));

        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, 1, y, 1, ap_col);
        cblas_chpr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, alpha, x, 1, y, 1, ap_row);

        assert_packed_close_f(ap_row, ap_col, 6, 1.0e-5F, "row-major");
        ASSERT_EQ_FLT(cimagf(ap_row[packed_index(0, 3, 0, 0)]), 0.0F, 1.0e-6F, "row-major diag 0 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap_row[packed_index(0, 3, 1, 1)]), 0.0F, 1.0e-6F, "row-major diag 1 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap_row[packed_index(0, 3, 2, 2)]), 0.0F, 1.0e-6F, "row-major diag 2 imag cleared");
    }
}

static void test_chpr2_zero_dimension_noop(void) {
    TEST_CASE("cblas_chpr2: zero dimension quick return leaves packed matrix unchanged");
    {
        float_complex alpha = fc(1.0f, 2.0f);
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[2] = {fc(-INFINITY, NAN), fc(NAN, INFINITY)};
        float_complex ap[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[3] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, ap);
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, original, 3, 0.0F), "zero-dimension");
    }
}

static void test_chpr2_offset_subset_windows(void) {
    TEST_CASE("cblas_chpr2: offset subset uses only embedded x/y windows and packed window");
    {
        float_complex alpha = fc(1.0f, 2.0f);
        float_complex ap_storage[8] = {fc(90.0f, 0.0f), fc(2.0f, 5.0f),  fc(8.0f, 3.0f), fc(6.0f, -7.0f),
                                       fc(-3.0f, 2.0f), fc(4.0f, -1.0f), fc(5.0f, 6.0f), fc(80.0f, 0.0f)};
        float_complex expected_storage[8];
        float_complex x_storage[7] = {fc(95.0f, 0.0f), fc(1.0f, -1.0f),  fc(85.0f, 0.0f), fc(2.0f, 0.5f),
                                      fc(75.0f, 0.0f), fc(-0.25f, 1.5f), fc(65.0f, 0.0f)};
        float_complex y_storage[7] = {fc(96.0f, 0.0f), fc(-0.5f, 1.0f),  fc(86.0f, 0.0f), fc(3.0f, -2.0f),
                                      fc(76.0f, 0.0f), fc(0.75f, 0.25f), fc(66.0f, 0.0f)};

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_hpr2_expected_f('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &expected_storage[1]);

        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &ap_storage[1]);
        assert_packed_close_f(&ap_storage[1], &expected_storage[1], 6, 1.0e-5f, "offset-subset");
        ASSERT_EQ_FLT(cimagf(ap_storage[1]), 0.0f, 1.0e-6f, "offset-subset diag 0 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap_storage[3]), 0.0f, 1.0e-6f, "offset-subset diag 1 imag cleared");
        ASSERT_EQ_FLT(cimagf(ap_storage[6]), 0.0f, 1.0e-6f, "offset-subset diag 2 imag cleared");
        assert_complex_close_f(ap_storage[0], expected_storage[0], 1.0e-6f, "offset-subset guard ap[0]");
        assert_complex_close_f(ap_storage[7], expected_storage[7], 1.0e-6f, "offset-subset guard ap[7]");
    }
}

int main(void) {
    srand(42);
    test_chpr2_upper_conjugation_and_diagonal();
    test_chpr2_lower_negative_stride();
    test_chpr2_zero_alpha_noop();
    test_chpr2_row_major_flips_uplo();
    test_chpr2_zero_dimension_noop();
    test_chpr2_offset_subset_windows();
    print_test_summary("chpr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
