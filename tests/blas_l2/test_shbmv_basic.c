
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

static void test_shbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_shbmv: zero dimension quick return leaves y unchanged");
    {
        float a[2] = {NAN, INFINITY};
        float x[2] = {NAN, INFINITY};
        float y[3] = {NAN, -0.0F, INFINITY};
        float expected[3] = {NAN, -0.0F, INFINITY};

        cblas_shbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, 1.5F, a, 2, x, 1, -0.25F, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "zero-dimension y unchanged");
    }
}

static void test_shbmv_offset_subset_windows(void) {
    TEST_CASE("cblas_shbmv: offset subset uses only embedded x and y windows");
    {
        int n = 3;
        int k = 1;
        int lda = 2;
        int incx = 2;
        int incy = 2;
        float alpha = 1.5F;
        float beta = -0.25F;
        float a[6] = {0.0F, 1.0F, 0.5F, 3.0F, 4.0F, 5.0F};
        float x_storage[7] = {90.0F, 1.0F, 80.0F, -2.0F, 70.0F, 0.75F, 60.0F};
        float y_storage[7] = {50.0F, 1.0F, 40.0F, 0.5F, 30.0F, -1.5F, 20.0F};
        float expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_hbmv_expected_f('U', n, k, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_shbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, a, lda, &x_storage[1], incx, beta, &y_storage[1], incy);
        assert_vector_close_f(&y_storage[1], &expected_storage[1], n, incy, 1.0e-6F, "offset-subset");
        ASSERT_EQ_FLT(y_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard y[0]");
        ASSERT_EQ_FLT(y_storage[2], expected_storage[2], 1.0e-6F, "offset-subset guard y[2]");
        ASSERT_EQ_FLT(y_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard y[4]");
        ASSERT_EQ_FLT(y_storage[6], expected_storage[6], 1.0e-6F, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_shbmv_upper_matches_expected();
    test_shbmv_lower_negative_strides();
    test_cblas_shbmv_row_major_flips_uplo();
    test_shbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_shbmv_offset_subset_windows();
    print_test_summary("shbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

