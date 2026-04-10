#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102 };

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

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int m, int n, int lda,
                                  float tol, const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_f(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void apply_gerc_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int j = 0; j < n; ++j) {
        int x_index = x_start;
        float_complex scaled_y = alpha * conjf(y[y_index]);

        for (int i = 0; i < m; ++i) {
            a[i + (j * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_geru_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int j = 0; j < n; ++j) {
        int x_index = x_start;
        float_complex scaled_y = alpha * y[y_index];

        for (int i = 0; i < m; ++i) {
            a[i + (j * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_row_major_gerc_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                            const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int i = 0; i < m; ++i) {
        int y_index = y_start;
        float_complex scaled_x = alpha * x[x_index];

        for (int j = 0; j < n; ++j) {
            a[(i * lda) + j] += scaled_x * conjf(y[y_index]);
            y_index += incy;
        }

        x_index += incx;
    }
}

static void apply_row_major_geru_expected_f(int m, int n, float_complex alpha, const float_complex *x, int incx,
                                            const float_complex *y, int incy, float_complex *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int i = 0; i < m; ++i) {
        int y_index = y_start;
        float_complex scaled_x = alpha * x[x_index];

        for (int j = 0; j < n; ++j) {
            a[(i * lda) + j] += scaled_x * y[y_index];
            y_index += incy;
        }

        x_index += incx;
    }
}

static void assert_row_major_matrix_close_f(const float_complex *actual, const float_complex *expected, int m, int n,
                                            int lda, float tol, const char *label_prefix) {
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_f(actual[(i * lda) + j], expected[(i * lda) + j], tol, label);
        }
    }
}

static void test_cgerc_conjugated_update(void) {
    TEST_SUITE("CGERC basic");
    TEST_CASE("cblas_cgerc: conjugated rank-1 update differs from geru");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float_complex alpha = fc(1.0F, 0.75F);
        float_complex x[2] = {fc(1.0F, -2.0F), fc(0.5F, 3.0F)};
        float_complex y[2] = {fc(-1.0F, 1.5F), fc(2.0F, -0.25F)};
        float_complex a[4] = {fc(1.0F, 0.0F), fc(2.0F, 1.0F), fc(3.0F, -1.0F), fc(4.0F, 0.5F)};
        float_complex expected[4];
        float_complex unconjugated[4];

        memcpy(expected, a, sizeof(a));
        memcpy(unconjugated, a, sizeof(a));
        apply_gerc_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);
        apply_geru_expected_f(m, n, alpha, x, 1, y, 1, unconjugated, lda);

        cblas_cgerc(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "basic");
        ASSERT_TRUE(fabsf(crealf(expected[0]) - crealf(unconjugated[0])) > 1.0e-4F ||
                        fabsf(cimagf(expected[0]) - cimagf(unconjugated[0])) > 1.0e-4F,
                    "gerc expected differs from geru for complex y");
    }
}

static void test_cgerc_negative_strides(void) {
    TEST_CASE("cblas_cgerc: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        float_complex alpha = fc(-0.5F, 1.5F);
        float_complex x[3] = {fc(2.0F, -1.0F), fc(-0.5F, 0.25F), fc(1.5F, 2.0F)};
        float_complex y[2] = {fc(3.0F, 0.5F), fc(-1.0F, -2.0F)};
        float_complex a[6] = {fc(0.0F, 0.0F), fc(1.0F, 1.0F), fc(2.0F, 2.0F),
                              fc(3.0F, 3.0F), fc(4.0F, 4.0F), fc(5.0F, 5.0F)};
        float_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_gerc_expected_f(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_cgerc(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);

        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "negative-stride");
    }
}

static void test_cgerc_zero_alpha_noop(void) {
    TEST_CASE("cblas_cgerc: zero alpha is a no-op");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex x[2] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F)};
        float_complex y[2] = {fc(-1.0F, 0.5F), fc(0.25F, -2.0F)};
        float_complex a[4] = {fc(1.0F, 0.0F), fc(2.0F, 1.0F), fc(3.0F, -1.0F), fc(4.0F, 0.5F)};
        float_complex expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_cgerc(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_f(a, expected, m, n, lda, 0.0F, "zero-alpha");
    }
}

static void test_cgerc_row_major_conjugation(void) {
    TEST_CASE("cblas_cgerc: row-major keeps conjugation on y");
    {
        int m = 2;
        int n = 3;
        int lda = 3;
        float_complex alpha = fc(-0.75F, 0.5F);
        float_complex x[2] = {fc(1.0F, -2.0F), fc(0.5F, 1.5F)};
        float_complex y[3] = {fc(-1.0F, 0.25F), fc(2.5F, -3.0F), fc(0.75F, 1.25F)};
        float_complex a[6] = {fc(0.5F, -1.0F), fc(2.0F, 0.0F),  fc(-3.0F, 2.0F),
                              fc(1.0F, 1.0F),  fc(-0.5F, 0.5F), fc(4.0F, -2.0F)};
        float_complex expected[6];
        float_complex unconjugated[6];

        memcpy(expected, a, sizeof(a));
        memcpy(unconjugated, a, sizeof(a));
        apply_row_major_gerc_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);
        apply_row_major_geru_expected_f(m, n, alpha, x, 1, y, 1, unconjugated, lda);

        cblas_cgerc(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_row_major_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "row-major");
        ASSERT_TRUE(fabsf(crealf(expected[1]) - crealf(unconjugated[1])) > 1.0e-4F ||
                        fabsf(cimagf(expected[1]) - cimagf(unconjugated[1])) > 1.0e-4F,
                    "row-major gerc differs from geru for complex y");
    }
}

int main(void) {
    srand(42);
    test_cgerc_conjugated_update();
    test_cgerc_negative_strides();
    test_cgerc_zero_alpha_noop();
    test_cgerc_row_major_conjugation();
    print_test_summary("cgerc basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
