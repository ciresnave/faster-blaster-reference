#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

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

static void apply_gemv_expected_f(char trans, int m, int n, float_complex alpha, const float_complex *a, int lda,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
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
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            float_complex sum = fc(0.0F, 0.0F);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                float_complex a_value = a[row + (col * lda)];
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

static void apply_row_major_gemv_expected_f(char trans, int m, int n, float_complex alpha, const float_complex *a,
                                            int lda, const float_complex *x, int incx, float_complex beta,
                                            float_complex *y, int incy) {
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
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[(row * lda) + col] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            float_complex sum = fc(0.0F, 0.0F);
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                float_complex a_value = a[(row * lda) + col];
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

static void test_cgemv_no_transpose_with_beta(void) {
    TEST_SUITE("CGEMV basic");
    TEST_CASE("cblas_cgemv: no-transpose with complex alpha/beta");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        float_complex alpha = fc(1.0F, -0.5F);
        float_complex beta = fc(-0.25F, 0.5F);
        float_complex a[6] = {fc(1.0F, 2.0F), fc(4.0F, -1.0F), fc(-2.0F, 1.0F),
                              fc(0.0F, 3.0F), fc(5.0F, -2.0F), fc(-1.0F, 4.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(0.5F, 2.0F), fc(-3.0F, 0.25F)};
        float_complex y[2] = {fc(2.0F, 1.0F), fc(-1.5F, 0.5F)};
        float_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('N', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 2, incy, 1.0e-5F, "no-transpose");
    }
}

static void test_cgemv_conj_trans_negative_strides(void) {
    TEST_CASE("cblas_cgemv: conjugate transpose with negative strides");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        float_complex alpha = fc(-0.75F, 1.25F);
        float_complex beta = fc(0.5F, -0.25F);
        float_complex a[6] = {fc(2.0F, -1.0F), fc(1.0F, 3.0F),  fc(-4.0F, 0.5F),
                              fc(2.5F, -2.0F), fc(0.25F, 1.5F), fc(-3.0F, -0.5F)};
        float_complex x[2] = {fc(1.0F, 2.0F), fc(-2.0F, 0.75F)};
        float_complex y[3] = {fc(0.5F, 0.25F), fc(-1.0F, 1.5F), fc(2.0F, -0.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('C', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgemv(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 3, incy, 1.0e-5F, "conj-transpose");
    }
}

static void test_cgemv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_cgemv: zero alpha only scales y by beta");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex beta = fc(-1.0F, 0.5F);
        float_complex a[4] = {fc(1.0F, 1.0F), fc(2.0F, 2.0F), fc(3.0F, 3.0F), fc(4.0F, 4.0F)};
        float_complex x[2] = {fc(5.0F, -1.0F), fc(-2.0F, 3.0F)};
        float_complex y[2] = {fc(1.5F, -0.5F), fc(-3.0F, 2.0F)};
        float_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('N', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 2, incy, 1.0e-6F, "zero-alpha");
    }
}

static void test_cgemv_row_major_conj_trans(void) {
    TEST_CASE("cblas_cgemv: row-major conjugate transpose");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        float_complex alpha = fc(0.75F, -1.5F);
        float_complex beta = fc(-0.25F, 0.5F);
        float_complex a[6] = {fc(1.0F, 2.0F), fc(-3.0F, 0.5F),  fc(0.25F, -1.0F),
                              fc(2.0F, 1.5F), fc(-4.0F, -0.5F), fc(3.0F, 2.0F)};
        float_complex x[3] = {fc(1.0F, -0.25F), fc(-2.0F, 1.0F), fc(0.5F, 3.0F)};
        float_complex y[2] = {fc(-1.0F, 0.25F), fc(2.5F, -1.5F)};
        float_complex expected[2];

        memcpy(expected, y, sizeof(y));
        apply_row_major_gemv_expected_f('C', m, n, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_cgemv(CBLAS_ROW_MAJOR, CBLAS_CONJ_TRANS, m, n, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 2, incy, 1.0e-5F, "row-major-conj-transpose");
    }
}

int main(void) {
    srand(42);
    test_cgemv_no_transpose_with_beta();
    test_cgemv_conj_trans_negative_strides();
    test_cgemv_zero_alpha_scales_y_only();
    test_cgemv_row_major_conj_trans();
    print_test_summary("cgemv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
