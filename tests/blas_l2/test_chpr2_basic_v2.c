#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return (col * (col + 1)) / 2 + row;
    }
    return col * n - (col * (col - 1)) / 2 + (row - col);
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
                ap[index] = fc(crealf(ap[index]) + crealf(update), 0.0F);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
            y_row_index += incy;
        }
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

static void assert_packed_prefix_close_f(const float_complex *actual, const float_complex *expected, int count,
                                         float tol, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, i);
        assert_complex_close_f(actual[i], expected[i], tol, label);
    }
}

static void assert_real_diagonal_f(float_complex value, float tol, const char *label) {
    ASSERT_EQ_FLT(cimagf(value), 0.0F, tol, label);
}

static void assert_buffer_index_unchanged_f(const float_complex *actual, const float_complex *expected, int index,
                                            float tol, const char *label) {
    float real_diff = fabsf(crealf(actual[index]) - crealf(expected[index]));
    float imag_diff = fabsf(cimagf(actual[index]) - cimagf(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset prefix update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_chpr2_subset_prefix_upper(void) {
    TEST_SUITE("CHPR2 basic v2");
    TEST_CASE("cblas_chpr2: subset packed prefix upper update preserves trailing tail");
    {
        const float tol = 1.0e-5F;
        float_complex alpha = fc(0.5F, -1.25F);
        float_complex x[2] = {fc(1.0F, -2.0F), fc(0.5F, 1.5F)};
        float_complex y[2] = {fc(-1.5F, 0.25F), fc(2.0F, -0.75F)};
        float_complex ap[6] = {fc(1.0F, 10.0F), fc(2.0F, 9.0F), fc(3.0F, 8.0F),
                               fc(40.0F, 4.0F), fc(41.0F, 3.0F), fc(42.0F, 2.0F)};
        float_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_f('U', 2, alpha, x, 1, y, 1, expected);
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_packed_prefix_close_f(ap, expected, 3, tol, "subset upper prefix");
        assert_real_diagonal_f(ap[0], tol, "subset upper diag0 imag zero");
        assert_real_diagonal_f(ap[2], tol, "subset upper diag1 imag zero");
        assert_buffer_index_unchanged_f(ap, expected, 3, tol, "subset upper tail 0");
        assert_buffer_index_unchanged_f(ap, expected, 5, tol, "subset upper tail 2");
    }
}

static void test_chpr2_subset_prefix_lower_negative_stride(void) {
    TEST_CASE("cblas_chpr2: subset packed prefix lower update accepts negative strides and preserves tail");
    {
        const float tol = 1.0e-5F;
        float_complex alpha = fc(-0.75F, 0.5F);
        float_complex x[3] = {fc(2.0F, -1.0F), fc(-1.0F, 0.25F), fc(0.5F, 1.5F)};
        float_complex y[3] = {fc(1.5F, 0.5F), fc(-2.0F, -1.0F), fc(3.0F, 0.25F)};
        float_complex ap[9] = {fc(3.0F, 12.0F), fc(4.0F, 11.0F), fc(5.0F, 10.0F), fc(6.0F, 9.0F), fc(7.0F, 8.0F),
                               fc(8.0F, 7.0F),  fc(90.0F, 6.0F), fc(91.0F, 5.0F), fc(92.0F, 4.0F)};
        float_complex expected[9];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_f('L', 3, alpha, x, -1, y, -1, expected);
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, ap);

        assert_packed_prefix_close_f(ap, expected, 6, tol, "subset lower prefix");
        assert_real_diagonal_f(ap[packed_index(0, 3, 0, 0)], tol, "subset lower diag0 imag zero");
        assert_real_diagonal_f(ap[packed_index(0, 3, 2, 2)], tol, "subset lower diag2 imag zero");
        assert_buffer_index_unchanged_f(ap, expected, 6, tol, "subset lower tail 0");
        assert_buffer_index_unchanged_f(ap, expected, 8, tol, "subset lower tail 2");
    }
}

static void test_chpr2_zero_n_subset_prefix_noop(void) {
    TEST_CASE("cblas_chpr2: subset packed prefix quick return on zero n leaves buffer untouched");
    {
        float_complex alpha = fc(2.0F, -1.0F);
        float_complex x[1] = {fc(3.0F, -4.0F)};
        float_complex y[1] = {fc(-2.0F, 0.25F)};
        float_complex ap[6] = {fc(5.0F, 1.0F), fc(6.0F, 2.0F), fc(7.0F, 3.0F),
                               fc(50.0F, 4.0F), fc(51.0F, 5.0F), fc(52.0F, 6.0F)};
        float_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, ap);

        assert_buffer_index_unchanged_f(ap, expected, 0, 0.0F, "zero n prefix");
        assert_buffer_index_unchanged_f(ap, expected, 5, 0.0F, "zero n tail");
    }
}

static void test_chpr2_zero_stride_subset_prefix_noop(void) {
    TEST_CASE("cblas_chpr2: subset packed prefix quick return on zero stride leaves buffer untouched");
    {
        float_complex alpha = fc(1.5F, 0.25F);
        float_complex x[1] = {fc(-2.0F, 1.0F)};
        float_complex y[2] = {fc(0.5F, -1.0F), fc(2.0F, 0.5F)};
        float_complex ap[6] = {fc(9.0F, 1.0F), fc(10.0F, 2.0F), fc(11.0F, 3.0F),
                               fc(60.0F, 4.0F), fc(61.0F, 5.0F), fc(62.0F, 6.0F)};
        float_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 2, alpha, x, 0, y, 1, ap);

        assert_buffer_index_unchanged_f(ap, expected, 0, 0.0F, "zero stride prefix");
        assert_buffer_index_unchanged_f(ap, expected, 4, 0.0F, "zero stride tail");
    }
}

static void test_chpr2_zero_alpha_subset_prefix_noop(void) {
    TEST_CASE("cblas_chpr2: subset packed prefix update with zero alpha is a no-op");
    {
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex x[2] = {fc(1.0F, 2.0F), fc(-0.5F, 1.5F)};
        float_complex y[2] = {fc(-1.5F, 0.25F), fc(2.0F, -0.75F)};
        float_complex ap[6] = {fc(13.0F, 1.0F), fc(14.0F, 2.0F), fc(15.0F, 3.0F),
                               fc(70.0F, 4.0F), fc(71.0F, 5.0F), fc(72.0F, 6.0F)};
        float_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_chpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_buffer_index_unchanged_f(ap, expected, 1, 0.0F, "zero alpha prefix");
        assert_buffer_index_unchanged_f(ap, expected, 5, 0.0F, "zero alpha tail");
    }
}

int main(void) {
    srand(42);
    test_chpr2_subset_prefix_upper();
    test_chpr2_subset_prefix_lower_negative_stride();
    test_chpr2_zero_n_subset_prefix_noop();
    test_chpr2_zero_stride_subset_prefix_noop();
    test_chpr2_zero_alpha_subset_prefix_noop();
    print_test_summary("chpr2 basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
