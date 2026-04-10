
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float symmetric_banded_entry_f(const float *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return 0.0F;
}

static void assert_close_f(float actual, float expected, float tol, const char *label) {
    ASSERT_EQ_FLT(actual, expected, tol, label);
}

static void assert_vector_close_f(const float *actual, const float *expected, int n, int incy, float tol,
                                  const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_close_f(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_hbmv_expected_f(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x,
                                  int incx, float beta, float *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_banded_entry_f(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_shbmv_upper_matches_expected(void) {
    TEST_SUITE("SHBMV basic");
    TEST_CASE("cblas_shbmv: upper symmetric banded multiply matches explicit expansion");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = 1;
        int incy = 1;
        float alpha = 1.5F;
        float beta = -0.25F;
        float a[6] = {0.0F, 1.0F, 0.5F, 3.0F, 4.0F, 5.0F};
        float x[3] = {1.0F, -2.0F, 0.75F};
        float y[3] = {1.0F, 0.5F, -1.5F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_f('U', n, k, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_shbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, a, lda, x, incx, beta, y, incy);
        assert_vector_close_f(y, expected, n, incy, 1.0e-6F, "upper");
    }
}

static void test_shbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_shbmv: lower symmetric banded multiply supports negative strides");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = -1;
        int incy = -1;
        float alpha = -0.5F;
        float beta = 0.75F;
        float a[6] = {2.0F, 1.0F, 3.0F, -1.5F, 6.0F, 0.0F};
        float x[3] = {3.0F, -2.0F, 1.0F};
        float y[3] = {1.0F, -3.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_f('L', n, k, alpha, a, lda, x, incx, beta, expected, incy);

        cblas_shbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, n, k, alpha, a, lda, x, incx, beta, y, incy);
        assert_vector_close_f(y, expected, n, incy, 1.0e-6F, "lower neg stride");
    }
}

static void test_cblas_shbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_shbmv: row-major matches flipped-uplo column-major path");
    {
        float a_lower[6] = {2.0F, 1.0F, 4.0F, -1.0F, 5.0F, 0.0F};
        float x[3] = {1.0F, -2.0F, 0.75F};
        float y_col[3] = {1.0F, 2.0F, -3.0F};
        float y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_shbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, 1.0F, a_lower, 2, x, 1, 0.0F, y_col, 1);
        cblas_shbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, 1.0F, a_lower, 2, x, 1, 0.0F, y_row, 1);

        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-6F, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_shbmv_upper_matches_expected();
    test_shbmv_lower_negative_strides();
    test_cblas_shbmv_row_major_flips_uplo();
    print_test_summary("shbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

