#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static double band_at_d(int m, int n, int kl, int ku, const double *a, int lda, int row, int col) {
    if (row < 0 || row >= m || col < 0 || col >= n) {
        return 0.0;
    }
    if (row < col - ku || row > col + kl) {
        return 0.0;
    }
    return a[(ku + row - col) + (col * lda)];
}

static void assert_vector_close_d(const double *actual, const double *expected, int n, int inc, double tol,
                                  const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_gbmv_expected_d(char trans, int m, int n, int kl, int ku, double alpha, const double *a, int lda,
                                  const double *x, int incx, double beta, double *y, int incy) {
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

    if (alpha == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                sum += band_at_d(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double sum = 0.0;
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                sum += band_at_d(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_dgbmv_no_transpose_banded_layout(void) {
    TEST_SUITE("DGBMV basic");
    TEST_CASE("cblas_dgbmv: no-transpose respects band storage layout");
    {
        int m = 4;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        double alpha = 1.25;
        double beta = -0.5;
        double a[16] = {0.0, 0.0, 7.0, 8.0, 0.0, 3.0, 4.0, 5.0, 1.0, 2.0, -1.0, 6.0, -2.0, 9.0, 10.0, 0.0};
        double x[4] = {1.0, -2.0, 0.25, 3.0};
        double y[4] = {0.5, -1.0, 2.0, -0.75};
        double expected[4];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_dgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 4, incy, 1.0e-12, "no-transpose");
    }
}

static void test_dgbmv_transpose_negative_strides(void) {
    TEST_CASE("cblas_dgbmv: transpose handles negative strides");
    {
        int m = 4;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = -1;
        int incy = -1;
        double alpha = -1.25;
        double beta = 0.25;
        double a[9] = {0.0, 4.0, 5.0, 1.0, 2.0, 6.0, -3.0, 3.5, 0.0};
        double x[4] = {2.0, -1.5, 0.75, -0.25};
        double y[3] = {1.0, -2.0, 0.25};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('T', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_dgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 3, incy, 1.0e-12, "transpose");
    }
}

static void test_dgbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_dgbmv: zero alpha only applies beta scaling");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 1;
        int incy = 1;
        double alpha = 0.0;
        double beta = -0.5;
        double a[9] = {0.0, 4.0, 5.0, 1.0, 2.0, 6.0, -3.0, 3.5, 0.0};
        double x[3] = {1.0, -2.0, 0.25};
        double y[3] = {1.5, -1.0, 0.75};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_d('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_dgbmv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_d(y, expected, 3, incy, 1.0e-12, "zero-alpha");
    }
}

static void test_dgbmv_row_major_flips_transpose_and_bands(void) {
    TEST_CASE("cblas_dgbmv: row-major matches flipped transpose and swapped bands");
    {
        int m = 3;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        double alpha = 0.75;
        double beta = -0.5;
        double a[16] = {0.0, 0.0, 4.0, 5.0, 0.0, 1.0, 2.0, 6.0, -3.0, 3.5, 7.0, -1.0, 8.0, 9.0, 10.0, 0.0};
        double x[4] = {1.0, -2.0, 0.25, 3.0};
        double y_col[3] = {0.5, -1.0, 2.0};
        double y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_dgbmv(CBLAS_COL_MAJOR, CBLAS_TRANS, n, m, ku, kl, alpha, a, lda, x, incx, beta, y_col, incy);
        cblas_dgbmv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y_row, incy);

        assert_vector_close_d(y_row, y_col, 3, incy, 1.0e-12, "row-major");
    }
}

int main(void) {
    srand(42);
    test_dgbmv_no_transpose_banded_layout();
    test_dgbmv_transpose_negative_strides();
    test_dgbmv_zero_alpha_scales_y_only();
    test_dgbmv_row_major_flips_transpose_and_bands();
    print_test_summary("dgbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

