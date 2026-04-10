
#include "../test_common.h"
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

extern void cblas_sbmv(int layout, int uplo, int n, int k, float alpha, const float *a, int lda, const float *x,
                       int incx, float beta, float *y, int incy);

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

static void assert_vector_close_f(const float *actual, const float *expected, int n, int incy, float tol,
                                  const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        ASSERT_EQ_FLT(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_sbmv_expected(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x, int incx,
                                float beta, float *y, int incy) {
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

static void test_sbmv_upper_matches_expected(void) {
    TEST_SUITE("SBMV basic");
    TEST_CASE("cblas_sbmv: upper symmetric banded multiply matches explicit expansion");
    {
        float a[6] = {0.0F, 1.0F, 0.5F, 3.0F, 4.0F, 5.0F};
        float x[3] = {1.0F, -2.0F, 0.75F};
        float y[3] = {1.0F, 0.5F, -1.5F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected('U', 3, 1, 1.5F, a, 2, x, 1, -0.25F, expected, 1);

        cblas_sbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, 1.5F, a, 2, x, 1, -0.25F, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "upper");
    }
}

static void test_sbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_sbmv: lower symmetric banded multiply supports negative strides");
    {
        float a[6] = {2.0F, 1.0F, 3.0F, -1.5F, 6.0F, 0.0F};
        float x[3] = {3.0F, -2.0F, 1.0F};
        float y[3] = {1.0F, -3.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected('L', 3, 1, -0.5F, a, 2, x, -1, 0.75F, expected, -1);

        cblas_sbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, -0.5F, a, 2, x, -1, 0.75F, y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-6F, "lower neg stride");
    }
}

static void test_sbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_sbmv: zero alpha leaves only beta-scaled y");
    {
        float a[3] = {2.0F, 0.0F, 3.0F};
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected('U', 2, 0, 0.0F, a, 2, x, 1, -0.5F, expected, 1);

        cblas_sbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0, 0.0F, a, 2, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_sbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_sbmv: row-major matches flipped-uplo column-major path");
    {
        float a_lower[6] = {2.0F, 1.0F, 4.0F, -1.0F, 5.0F, 0.0F};
        float x[3] = {1.0F, -2.0F, 0.75F};
        float y_col[3] = {1.0F, 2.0F, -3.0F};
        float y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_sbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, 1.0F, a_lower, 2, x, 1, 0.0F, y_col, 1);
        cblas_sbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, 1.0F, a_lower, 2, x, 1, 0.0F, y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-6F, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_sbmv_upper_matches_expected();
    test_sbmv_lower_negative_strides();
    test_sbmv_zero_alpha_scales_y_only();
    test_sbmv_row_major_flips_uplo();
    print_test_summary("sbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

