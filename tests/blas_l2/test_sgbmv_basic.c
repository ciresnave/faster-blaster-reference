#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static float band_at_f(int m, int n, int kl, int ku, const float *a, int lda, int row, int col) {
    if (row < 0 || row >= m || col < 0 || col >= n) {
        return 0.0F;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0F;
    }
    return a[(ku + row - col) + (col * lda)];
}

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

static void apply_gbmv_expected_f(char trans, int m, int n, int kl, int ku, float alpha, const float *a, int lda,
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
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                sum += band_at_f(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            float sum = 0.0F;
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                sum += band_at_f(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_sgbmv_no_transpose_banded_layout(void) {
    TEST_SUITE("SGBMV basic");
    TEST_CASE("cblas_sgbmv: no-transpose respects band storage layout");
    {
        int m = 4;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        float alpha = 1.25F;
        float beta = -0.5F;
        float a[16] = {0.0F, 0.0F, 7.0F,  8.0F, 0.0F,  3.0F, 4.0F,  5.0F,
                       1.0F, 2.0F, -1.0F, 6.0F, -2.0F, 9.0F, 10.0F, 0.0F};
        float x[4] = {1.0F, -2.0F, 0.25F, 3.0F};
        float y[4] = {0.5F, -1.0F, 2.0F, -0.75F};
        float expected[4];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_sgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 4, incy, 1.0e-6F, "no-transpose");
    }
}

static void test_sgbmv_transpose_negative_strides(void) {
    TEST_CASE("cblas_sgbmv: transpose handles negative strides");
    {
        int m = 4;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = -1;
        int incy = -1;
        float alpha = -1.25F;
        float beta = 0.25F;
        float a[9] = {0.0F, 4.0F, 5.0F, 1.0F, 2.0F, 6.0F, -3.0F, 3.5F, 0.0F};
        float x[4] = {2.0F, -1.5F, 0.75F, -0.25F};
        float y[3] = {1.0F, -2.0F, 0.25F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('T', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_sgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 3, incy, 1.0e-6F, "transpose");
    }
}

static void test_sgbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_sgbmv: zero alpha only applies beta scaling");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 1;
        int incy = 1;
        float alpha = 0.0F;
        float beta = -0.5F;
        float a[9] = {0.0F, 4.0F, 5.0F, 1.0F, 2.0F, 6.0F, -3.0F, 3.5F, 0.0F};
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y[3] = {1.5F, -1.0F, 0.75F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_f('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_sgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_f(y, expected, 3, incy, 1.0e-6F, "zero-alpha");
    }
}

static void test_sgbmv_row_major_flips_transpose_and_bands(void) {
    TEST_CASE("cblas_sgbmv: row-major matches flipped transpose and swapped bands");
    {
        int m = 3;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        float alpha = 0.75F;
        float beta = -0.5F;
        float a[16] = {0.0F,  0.0F, 4.0F, 5.0F,  0.0F, 1.0F, 2.0F,  6.0F,
                       -3.0F, 3.5F, 7.0F, -1.0F, 8.0F, 9.0F, 10.0F, 0.0F};
        float x[4] = {1.0F, -2.0F, 0.25F, 3.0F};
        float y_col[3] = {0.5F, -1.0F, 2.0F};
        float y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_sgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, n, m, ku, kl, alpha, a, lda, x, incx, beta, y_col, incy);
        cblas_sgbmv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y_row, incy);

        assert_vector_close_f(y_row, y_col, 3, incy, 1.0e-6F, "row-major");
    }
}

int main(void) {
    srand(42);
    test_sgbmv_no_transpose_banded_layout();
    test_sgbmv_transpose_negative_strides();
    test_sgbmv_zero_alpha_scales_y_only();
    test_sgbmv_row_major_flips_transpose_and_bands();
    print_test_summary("sgbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

