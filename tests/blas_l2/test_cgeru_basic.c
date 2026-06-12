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

static void test_cgeru_basic_update(void) {
    TEST_SUITE("CGERU basic");
    TEST_CASE("cblas_cgeru: unconjugated rank-1 update");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        float_complex alpha = fc(1.0F, -0.5F);
        float_complex x[2] = {fc(1.0F, 2.0F), fc(-2.0F, 0.5F)};
        float_complex y[3] = {fc(0.5F, -1.0F), fc(3.0F, 0.25F), fc(-1.5F, 2.0F)};
        float_complex a[6] = {fc(1.0F, 0.5F), fc(2.0F, -1.0F), fc(-3.0F, 1.5F),
                              fc(0.0F, 2.0F), fc(4.0F, -0.5F), fc(-2.0F, 3.0F)};
        float_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_geru_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_cgeru(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "basic");
    }
}

static void test_cgeru_negative_strides(void) {
    TEST_CASE("cblas_cgeru: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        float_complex alpha = fc(-0.75F, 1.25F);
        float_complex x[3] = {fc(2.0F, -1.0F), fc(-0.5F, 0.25F), fc(1.5F, 2.0F)};
        float_complex y[2] = {fc(3.0F, 0.5F), fc(-1.0F, -2.0F)};
        float_complex a[6] = {fc(0.0F, 0.0F), fc(1.0F, 1.0F), fc(2.0F, 2.0F),
                              fc(3.0F, 3.0F), fc(4.0F, 4.0F), fc(5.0F, 5.0F)};
        float_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_geru_expected_f(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_cgeru(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);

        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "negative-stride");
    }
}

static void test_cgeru_zero_alpha_noop(void) {
    TEST_CASE("cblas_cgeru: zero alpha is a no-op");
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
        cblas_cgeru(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_f(a, expected, m, n, lda, 0.0F, "zero-alpha");
    }
}

static void test_cgeru_row_major_update(void) {
    TEST_CASE("cblas_cgeru: row-major update");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        float_complex alpha = fc(0.25F, -1.5F);
        float_complex x[3] = {fc(1.0F, -2.0F), fc(-0.5F, 0.75F), fc(2.0F, 1.5F)};
        float_complex y[2] = {fc(-1.5F, 0.5F), fc(0.25F, -3.0F)};
        float_complex a[6] = {fc(0.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F),
                              fc(1.5F, 2.5F), fc(4.0F, -2.0F), fc(-0.75F, 1.25F)};
        float_complex expected[6];

        memcpy(expected, a, sizeof(a));
        apply_row_major_geru_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_cgeru(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);

        assert_row_major_matrix_close_f(a, expected, m, n, lda, 1.0e-5F, "row-major");
    }
}

static void test_cgeru_zero_dimension_quick_return_leaves_a_unchanged(void) {
    TEST_CASE("cblas_cgeru: zero dimension quick return leaves matrix unchanged");
    {
        float_complex alpha = fc(1.0F, -0.5F);
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[2] = {fc(-INFINITY, NAN), fc(NAN, INFINITY)};
        float_complex a[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN), fc(-0.0F, NAN)};
        float_complex expected[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-0.0F, NAN)};

        cblas_cgeru(CBLAS_COL_MAJOR, 0, 2, alpha, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected, 4, 0.0F), "zero-dimension");
    }
}

static void test_cgeru_offset_windows_update_only_target_region(void) {
    TEST_CASE("cblas_cgeru: offset x/y and embedded matrix window update only target region");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        float_complex alpha = fc(-0.75F, 1.25F);
        float_complex x_storage[6] = {fc(-9.0F, 1.0F),  fc(2.0F, -1.0F), fc(8.0F, -3.0F),
                                      fc(-0.5F, 0.25F), fc(7.0F, 4.0F),  fc(6.0F, 6.0F)};
        float_complex y_storage[6] = {fc(-7.0F, 2.0F),  fc(3.0F, 0.5F), fc(5.0F, -4.0F),
                                      fc(-1.0F, -2.0F), fc(4.0F, 3.0F), fc(3.5F, -2.5F)};
        float_complex a_storage[12] = {fc(50.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 1.0F), fc(51.0F, 0.0F),
                                       fc(52.0F, 0.0F), fc(2.0F, 2.0F), fc(3.0F, 3.0F), fc(53.0F, 0.0F),
                                       fc(54.0F, 0.0F), fc(4.0F, 4.0F), fc(5.0F, 5.0F), fc(55.0F, 0.0F)};
        float_complex expected_storage[12];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_geru_expected_f(m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_cgeru(CBLAS_COL_MAJOR, m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1], lda);

        assert_matrix_close_f(&a_storage[1], &expected_storage[1], m, n, lda, 1.0e-5F, "offset window");
        assert_complex_close_f(a_storage[0], fc(50.0F, 0.0F), 1.0e-5F, "a guard 0");
        assert_complex_close_f(a_storage[3], fc(51.0F, 0.0F), 1.0e-5F, "a guard 3");
        assert_complex_close_f(a_storage[4], fc(52.0F, 0.0F), 1.0e-5F, "a guard 4");
        assert_complex_close_f(a_storage[7], fc(53.0F, 0.0F), 1.0e-5F, "a guard 7");
        assert_complex_close_f(a_storage[8], fc(54.0F, 0.0F), 1.0e-5F, "a guard 8");
        assert_complex_close_f(a_storage[11], fc(55.0F, 0.0F), 1.0e-5F, "a guard 11");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-5F, "x guard before");
        assert_complex_close_f(x_storage[5], fc(6.0F, 6.0F), 1.0e-5F, "x guard after");
        assert_complex_close_f(y_storage[0], fc(-7.0F, 2.0F), 1.0e-5F, "y guard before");
        assert_complex_close_f(y_storage[5], fc(3.5F, -2.5F), 1.0e-5F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_cgeru_basic_update();
    test_cgeru_negative_strides();
    test_cgeru_zero_alpha_noop();
    test_cgeru_row_major_update();
    test_cgeru_zero_dimension_quick_return_leaves_a_unchanged();
    test_cgeru_offset_windows_update_only_target_region();
    print_test_summary("cgeru basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
