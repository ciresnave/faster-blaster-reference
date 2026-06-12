#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static void apply_her2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *a, int lda) {
    float_complex alpha_conj = conjf(alpha);
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_i_index = x_start;
    int y_i_index = y_start;
    int upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        float_complex x_i = x[x_i_index];
        float_complex y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            float_complex update = (alpha * x_i * conjf(y[y_j_index])) + (alpha_conj * y_i * conjf(x[x_j_index]));

            if (i == j) {
                a[a_index] = fc(crealf(a[a_index]) + crealf(update), 0.0F);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
            y_j_index += incy;
        }

        x_i_index += incx;
        y_i_index += incy;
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

static void assert_real_diagonal_f(float_complex value, float tol, const char *label) {
    ASSERT_EQ_FLT(cimagf(value), 0.0F, tol, label);
}

static void assert_buffer_index_unchanged_f(const float_complex *actual, const float_complex *expected, int index,
                                            float tol, const char *label) {
    float real_diff = fabsf(crealf(actual[index]) - crealf(expected[index]));
    float imag_diff = fabsf(cimagf(actual[index]) - cimagf(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_cher2_subset_offset_upper(void) {
    TEST_SUITE("CHER2 basic v2");
    TEST_CASE("cblas_cher2: subset offset upper update preserves surrounding border");
    {
        const float tol = 1.0e-5F;
        const int lda = 5;
        const int offset = 1 + lda;
        float_complex alpha = fc(0.5F, -1.25F);
        float_complex x[2] = {fc(1.0F, -2.0F), fc(0.5F, 1.5F)};
        float_complex y[2] = {fc(-1.5F, 0.25F), fc(2.0F, -0.75F)};
        float_complex a[20];
        float_complex expected[20];

        for (int i = 0; i < 20; ++i) {
            a[i] = fc((float)(i + 1), (float)(40 - i));
        }

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('U', 2, alpha, x, 1, y, 1, &expected[offset], lda);
        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, &a[offset], lda);

        assert_complex_close_f(a[offset], expected[offset], tol, "subset diag00");
        assert_complex_close_f(a[offset + lda], expected[offset + lda], tol, "subset off01");
        ASSERT_EQ_FLT(crealf(a[offset + 1 + lda]), crealf(expected[offset + 1 + lda]), tol, "subset diag11 real");
        ASSERT_EQ_FLT(cimagf(a[offset + 1 + lda]), 0.0F, tol, "subset diag11 imag zero");
        assert_buffer_index_unchanged_f(a, expected, offset - 1, tol, "subset prefix border");
        assert_buffer_index_unchanged_f(a, expected, 3 + (3 * lda), tol, "subset suffix border");
    }
}

static void test_cher2_subset_lower_nonunit_stride(void) {
    TEST_CASE("cblas_cher2: subset lower update accepts non-unit stride inputs");
    {
        const float tol = 1.0e-5F;
        const int lda = 6;
        const int offset = 2 + lda;
        float_complex alpha = fc(-0.75F, 0.5F);
        float_complex x_storage[5] = {fc(1.0F, 2.0F), fc(90.0F, -90.0F), fc(-0.5F, 1.25F),
                                      fc(91.0F, -91.0F), fc(2.0F, -1.0F)};
        float_complex y_storage[5] = {fc(0.25F, -1.0F), fc(77.0F, 70.0F), fc(1.5F, 0.5F),
                                      fc(78.0F, 71.0F), fc(-2.0F, 1.75F)};
        float_complex a[30];
        float_complex expected[30];

        for (int i = 0; i < 30; ++i) {
            a[i] = fc((float)(10 + i), (float)(90 - i));
        }

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('l', 3, alpha, x_storage, 2, y_storage, 2, &expected[offset], lda);
        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x_storage, 2, y_storage, 2, &a[offset], lda);

        assert_complex_close_f(a[offset], expected[offset], tol, "lower subset diag00");
        assert_complex_close_f(a[offset + 1], expected[offset + 1], tol, "lower subset row1col0");
        assert_real_diagonal_f(a[offset + 2 + (2 * lda)], tol, "lower subset diag22 imag zero");
        assert_buffer_index_unchanged_f(a, expected, offset - 1, tol, "lower subset left border");
        assert_buffer_index_unchanged_f(a, expected, 5 + (3 * lda), tol, "lower subset bottom border");
    }
}

static void test_cher2_zero_stride_subset_noop(void) {
    TEST_CASE("cblas_cher2: subset quick return on zero stride leaves data untouched");
    {
        const int lda = 4;
        const int offset = 1 + lda;
        float_complex alpha = fc(2.0F, -1.0F);
        float_complex x[1] = {fc(3.0F, -4.0F)};
        float_complex y[2] = {fc(-2.0F, 0.25F), fc(1.0F, 1.0F)};
        float_complex a[16];
        float_complex expected[16];

        for (int i = 0; i < 16; ++i) {
            a[i] = fc((float)(20 + i), (float)(10 - i));
        }

        memcpy(expected, a, sizeof(a));
        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 0, y, 1, &a[offset], lda);

        assert_buffer_index_unchanged_f(a, expected, offset, 0.0F, "zero stride subset diag");
        assert_buffer_index_unchanged_f(a, expected, offset + lda, 0.0F, "zero stride subset offdiag");
    }
}

static void test_cher2_zero_alpha_subset_noop(void) {
    TEST_CASE("cblas_cher2: subset update with zero alpha is a no-op");
    {
        const int lda = 5;
        const int offset = 1 + (2 * lda);
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex x[2] = {fc(-1.0F, 0.5F), fc(2.5F, -3.0F)};
        float_complex y[2] = {fc(0.25F, 1.25F), fc(-1.5F, 2.0F)};
        float_complex a[25];
        float_complex expected[25];

        for (int i = 0; i < 25; ++i) {
            a[i] = fc((float)(50 + i), (float)(70 - i));
        }

        memcpy(expected, a, sizeof(a));
        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 2, alpha, x, 1, y, 1, &a[offset], lda);

        assert_buffer_index_unchanged_f(a, expected, offset, 0.0F, "zero alpha subset diag");
        assert_buffer_index_unchanged_f(a, expected, offset + 1, 0.0F, "zero alpha subset lower entry");
    }
}

int main(void) {
    srand(42);
    test_cher2_subset_offset_upper();
    test_cher2_subset_lower_nonunit_stride();
    test_cher2_zero_stride_subset_noop();
    test_cher2_zero_alpha_subset_noop();
    print_test_summary("cher2 basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}