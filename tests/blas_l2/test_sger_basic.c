
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102 };

static void assert_matrix_close_f(const float *actual, const float *expected, int m, int n, int lda, float tol,
                                  const char *label_prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void assert_row_major_matrix_close_f(const float *actual, const float *expected, int m, int n, int lda,
                                            float tol, const char *label_prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];

            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, row, col);
            ASSERT_EQ_FLT(actual[(row * lda) + col], expected[(row * lda) + col], tol, label);
        }
    }
}

static void apply_ger_expected_f(int m, int n, float alpha, const float *x, int incx, const float *y, int incy,
                                 float *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int y_index = y_start;

    for (int col = 0; col < n; ++col) {
        int x_index = x_start;
        float scaled_y = alpha * y[y_index];

        for (int row = 0; row < m; ++row) {
            a[row + (col * lda)] += x[x_index] * scaled_y;
            x_index += incx;
        }

        y_index += incy;
    }
}

static void apply_row_major_ger_expected_f(int m, int n, float alpha, const float *x, int incx, const float *y,
                                           int incy, float *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - m) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_index = x_start;

    for (int row = 0; row < m; ++row) {
        int y_index = y_start;
        float scaled_x = alpha * x[x_index];

        for (int col = 0; col < n; ++col) {
            a[(row * lda) + col] += scaled_x * y[y_index];
            y_index += incy;
        }

        x_index += incx;
    }
}

static void test_sger_basic_update(void) {
    TEST_SUITE("SGER basic");
    TEST_CASE("cblas_sger: rank-1 update modifies full matrix");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        float alpha = 1.25F;
        float x[2] = {1.0F, -2.0F};
        float y[3] = {0.5F, 3.0F, -1.5F};
        float a[6] = {1.0F, 2.0F, -3.0F, 0.0F, 4.0F, -2.0F};
        float expected[6];

        memcpy(expected, a, sizeof(a));
        apply_ger_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_sger(CBLAS_COL_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-6F, "basic");
    }
}

static void test_sger_negative_strides(void) {
    TEST_CASE("cblas_sger: negative strides update correct elements");
    {
        int m = 3;
        int n = 2;
        int lda = 3;
        float alpha = -0.75F;
        float x[3] = {2.0F, -0.5F, 1.5F};
        float y[2] = {3.0F, -1.0F};
        float a[6] = {0.0F, 1.0F, 2.0F, 3.0F, 4.0F, 5.0F};
        float expected[6];

        memcpy(expected, a, sizeof(a));
        apply_ger_expected_f(m, n, alpha, x, -1, y, -1, expected, lda);

        cblas_sger(CBLAS_COL_MAJOR, m, n, alpha, x, -1, y, -1, a, lda);
        assert_matrix_close_f(a, expected, m, n, lda, 1.0e-6F, "negative-stride");
    }
}

static void test_sger_zero_alpha_noop(void) {
    TEST_CASE("cblas_sger: zero alpha is a no-op");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float expected[4];
        float x[2] = {1.0F, 2.0F};
        float y[2] = {-1.0F, 0.25F};

        memcpy(expected, a, sizeof(a));
        cblas_sger(CBLAS_COL_MAJOR, m, n, 0.0F, x, 1, y, 1, a, lda);
        assert_matrix_close_f(a, expected, m, n, lda, 0.0F, "zero-alpha");
    }
}

static void test_sger_row_major_update(void) {
    TEST_CASE("cblas_sger: row-major update");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        float alpha = 0.25F;
        float x[3] = {1.0F, -0.5F, 2.0F};
        float y[2] = {-1.5F, 0.25F};
        float a[6] = {0.0F, 2.0F, -3.0F, 1.5F, 4.0F, -0.75F};
        float expected[6];

        memcpy(expected, a, sizeof(a));
        apply_row_major_ger_expected_f(m, n, alpha, x, 1, y, 1, expected, lda);

        cblas_sger(CBLAS_ROW_MAJOR, m, n, alpha, x, 1, y, 1, a, lda);
        assert_row_major_matrix_close_f(a, expected, m, n, lda, 1.0e-6F, "row-major");
    }
}

static void test_sger_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_sger: zero dimension quick return leaves matrix unchanged");
    {
        float a[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float x[2] = {NAN, INFINITY};
        float y[2] = {-INFINITY, NAN};

        cblas_sger(CBLAS_COL_MAJOR, 0, 2, 1.25F, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_float_array_ieee(a, expected, 4, 0.0F), "zero dimension");
    }
}

static void test_sger_offset_windows_match_expected(void) {
    TEST_CASE("cblas_sger: offset x/y and embedded submatrix match expected result");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        float alpha = -1.25F;
        float a_storage[10] = {50.0F, 1.0F, 41.0F, 42.0F, 43.0F, -3.0F, 4.0F, 44.0F, 45.0F, 51.0F};
        float x_storage[5] = {-9.0F, 2.0F, 8.0F, -1.5F, 7.0F};
        float y_storage[5] = {-8.0F, 0.5F, 6.0F, -2.0F, 5.0F};
        float expected_storage[10];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_ger_expected_f(m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_sger(CBLAS_COL_MAJOR, m, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1], lda);

        assert_matrix_close_f(&a_storage[1], &expected_storage[1], m, n, lda, 1.0e-6F, "offset window");
        ASSERT_EQ_FLT(a_storage[0], 50.0F, 1.0e-6F, "a guard before");
        ASSERT_EQ_FLT(a_storage[3], 42.0F, 1.0e-6F, "a pad 1");
        ASSERT_EQ_FLT(a_storage[4], 43.0F, 1.0e-6F, "a pad 2");
        ASSERT_EQ_FLT(a_storage[7], 44.0F, 1.0e-6F, "a pad 3");
        ASSERT_EQ_FLT(a_storage[8], 45.0F, 1.0e-6F, "a pad 4");
        ASSERT_EQ_FLT(a_storage[9], 51.0F, 1.0e-6F, "a guard after");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "x guard before");
        ASSERT_EQ_FLT(x_storage[4], 7.0F, 1.0e-6F, "x guard after");
        ASSERT_EQ_FLT(y_storage[0], -8.0F, 1.0e-6F, "y guard before");
        ASSERT_EQ_FLT(y_storage[4], 5.0F, 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_sger_basic_update();
    test_sger_negative_strides();
    test_sger_zero_alpha_noop();
    test_sger_row_major_update();
    test_sger_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_sger_offset_windows_match_expected();
    print_test_summary("sger basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

