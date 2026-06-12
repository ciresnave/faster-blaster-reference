#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static void assert_vector_close_f(const float *actual, const float *expected, int n, int inc, float tol,
                                  const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_gemv_expected_f(char trans, int m, int n, float alpha, const float *a, int lda, const float *x,
                                  int incx, float beta, float *y, int incy) {
    int transpose = (trans == 'T' || trans == 't');
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (alpha == 0.0F) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;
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
            float sum = 0.0F;
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void apply_row_major_gemv_expected_f(char trans, int m, int n, float alpha, const float *a, int lda,
                                            const float *x, int incx, float beta, float *y, int incy) {
    int transpose = (trans == 'T' || trans == 't');
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (alpha == 0.0F) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;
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
            float sum = 0.0F;
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                sum += a[(row * lda) + col] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_sgemv_no_transpose_with_beta(void) {
    TEST_SUITE("SGEMV basic");
    TEST_CASE("cblas_sgemv: no-transpose with beta");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        float alpha = 1.25F;
        float beta = -0.5F;
        float a[6] = {1.0F, 4.0F, -2.0F, 0.0F, 5.0F, -1.0F};
        float x[3] = {1.0F, 0.5F, -3.0F};
        float y[2] = {2.0F, -1.5F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('N', m, n, alpha, a, lda, x, 1, beta, expected, 1);

        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, 1, beta, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "no-transpose");
    }
}

static void test_sgemv_transpose_negative_strides(void) {
    TEST_CASE("cblas_sgemv: transpose with negative strides");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        float alpha = -0.75F;
        float beta = 0.5F;
        float a[6] = {2.0F, 1.0F, -4.0F, 2.5F, 0.25F, -3.0F};
        float x[2] = {1.0F, -2.0F};
        float y[3] = {0.5F, -1.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('T', m, n, alpha, a, lda, x, -1, beta, expected, -1);

        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, alpha, a, lda, x, -1, beta, y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-6F, "transpose-neg-stride");
    }
}

static void test_sgemv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_sgemv: zero alpha only scales y by beta");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float x[2] = {5.0F, -2.0F};
        float y[2] = {1.5F, -3.0F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_f('N', m, n, 0.0F, a, lda, x, 1, -1.0F, expected, 1);

        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, 0.0F, a, lda, x, 1, -1.0F, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero-alpha");
    }
}

static void test_sgemv_row_major_no_transpose(void) {
    TEST_CASE("cblas_sgemv: row-major no-transpose");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        float alpha = 0.25F;
        float beta = 1.0F;
        float a[6] = {1.0F, -2.0F, 0.5F, 3.0F, -1.5F, 2.0F};
        float x[2] = {-1.5F, 0.25F};
        float y[3] = {0.0F, 2.0F, -3.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_row_major_gemv_expected_f('N', m, n, alpha, a, lda, x, 1, beta, expected, 1);

        cblas_sgemv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, 1, beta, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "row-major");
    }
}

static void test_sgemv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_sgemv: zero dimension quick return leaves y unchanged");
    {
        float a[2] = {INFINITY, NAN};
        float x[2] = {NAN, INFINITY};
        float y[3] = {NAN, -0.0F, INFINITY};
        float expected[3] = {NAN, -0.0F, INFINITY};

        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, 0, 2, 1.25F, a, 1, x, 1, -0.5F, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "zero-dimension y unchanged");
    }
}

static void test_sgemv_offset_subset_windows(void) {
    TEST_CASE("cblas_sgemv: offset subset uses only embedded x and y windows");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = 2;
        int incy = 2;
        float alpha = 1.25F;
        float beta = -0.5F;
        float a[6] = {1.0F, 4.0F, -2.0F, 0.0F, 5.0F, -1.0F};
        float x_storage[7] = {90.0F, 1.0F, 80.0F, 0.5F, 70.0F, -3.0F, 60.0F};
        float y_storage[5] = {50.0F, 2.0F, 40.0F, -1.5F, 30.0F};
        float expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gemv_expected_f('N', m, n, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_sgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, &x_storage[1], incx, beta, &y_storage[1],
                    incy);
        assert_vector_close_f(&y_storage[1], &expected_storage[1], 2, incy, 1.0e-6F, "offset-subset");
        ASSERT_EQ_FLT(y_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard y[0]");
        ASSERT_EQ_FLT(y_storage[2], expected_storage[2], 1.0e-6F, "offset-subset guard y[2]");
        ASSERT_EQ_FLT(y_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard y[4]");
    }
}

int main(void) {
    srand(42);
    test_sgemv_no_transpose_with_beta();
    test_sgemv_transpose_negative_strides();
    test_sgemv_zero_alpha_scales_y_only();
    test_sgemv_row_major_no_transpose();
    test_sgemv_zero_dimension_quick_return_leaves_y_unchanged();
    test_sgemv_offset_subset_windows();
    print_test_summary("sgemv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

