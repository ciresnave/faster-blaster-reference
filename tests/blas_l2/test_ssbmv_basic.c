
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

static void apply_sbmv_expected_f(char uplo, int n, int k, float alpha, const float *a, int lda, const float *x,
                                  int incx, float beta, float *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        int y_index = y_start + (row * incy);
        int col_begin = (row - k > 0) ? (row - k) : 0;
        int col_end = (row + k < n) ? (row + k) : (n - 1);
        int x_index = x_start + (col_begin * incx);

        for (int col = col_begin; col <= col_end; ++col) {
            sum += symmetric_banded_entry_f(a, lda, k, upper, row, col) * x[x_index];
            x_index += incx;
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_ssbmv_upper_respects_banded_storage(void) {
    TEST_SUITE("SSBMV basic");
    TEST_CASE("cblas_ssbmv: upper symmetric banded multiply respects storage layout");
    {
        float a[12] = {0.0F, 0.0F, 4.0F, 5.0F, 0.0F, 1.0F, -2.0F, 6.0F, 3.0F, -1.5F, 7.0F, 8.0F};
        float x[4] = {1.0F, -2.0F, 0.25F, 3.0F};
        float y[4] = {0.5F, -1.0F, 2.0F, -0.75F};
        float expected[4];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_f('U', 4, 2, 1.25F, a, 3, x, 1, -0.5F, expected, 1);

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 4, 2, 1.25F, a, 3, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 4, 1, 1.0e-6F, "upper");
    }
}

static void test_ssbmv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_ssbmv: lower symmetric banded multiply supports negative strides");
    {
        float a[12] = {3.0F, 1.0F, 4.0F, -2.0F, 5.0F, -1.5F, 6.0F, 0.5F, 7.0F, 2.0F, 8.0F, 0.0F};
        float x[4] = {2.0F, -1.5F, 0.75F, -0.25F};
        float y[4] = {1.0F, -2.0F, 0.25F, 3.5F};
        float expected[4];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_f('L', 4, 2, -1.25F, a, 3, x, -1, 0.25F, expected, -1);

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 4, 2, -1.25F, a, 3, x, -1, 0.25F, y, -1);
        assert_vector_close_f(y, expected, 4, -1, 1.0e-6F, "lower neg stride");
    }
}

static void test_ssbmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_ssbmv: zero alpha only applies beta scaling");
    {
        float a[9] = {0.0F, 4.0F, 5.0F, 1.0F, 2.0F, 6.0F, -3.0F, 3.5F, 7.0F};
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y[3] = {1.5F, -1.0F, 0.75F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_f('U', 3, 2, 0.0F, a, 3, x, 1, -0.5F, expected, 1);

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 2, 0.0F, a, 3, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "zero-alpha");
    }
}

static void test_ssbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_ssbmv: row-major matches flipped uplo");
    {
        float a_lower[12] = {4.0F, 1.0F, 5.0F, -2.0F, 6.0F, 3.0F, 7.0F, -1.5F, 8.0F, 2.5F, 9.0F, 0.0F};
        float x[4] = {1.0F, -2.0F, 0.25F, 3.0F};
        float y_col[4] = {0.5F, -1.0F, 2.0F, -0.75F};
        float y_row[4];

        memcpy(y_row, y_col, sizeof(y_col));

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 4, 2, 0.75F, a_lower, 3, x, 1, -0.5F, y_col, 1);
        cblas_ssbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 4, 2, 0.75F, a_lower, 3, x, 1, -0.5F, y_row, 1);

        assert_vector_close_f(y_row, y_col, 4, 1, 1.0e-6F, "row-major");
    }
}

static void test_ssbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_ssbmv: zero dimension quick return leaves y unchanged");
    {
        float alpha = 1.25F;
        float beta = -0.5F;
        float a[2] = {NAN, INFINITY};
        float x[2] = {NAN, INFINITY};
        float y[3] = {NAN, -0.0F, FLT_TRUE_MIN};
        float original[3] = {NAN, -0.0F, FLT_TRUE_MIN};

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, original, 3, 0.0F), "zero-dimension y");
    }
}

static void test_ssbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_ssbmv: offset x/y and embedded band window match expected result");
    {
        int n = 2;
        int k = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        float alpha = -1.25F;
        float beta = 0.25F;
        float a_storage[8] = {50.0F, 0.0F, 0.0F, 4.0F, 51.0F, 1.0F, 3.0F, 52.0F};
        float x_storage[5] = {-9.0F, 2.0F, 8.0F, -1.5F, 7.0F};
        float y_storage[5] = {-7.0F, 1.0F, 5.0F, -2.0F, 4.0F};
        float expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_sbmv_expected_f('U', n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1],
                              incy);

        cblas_ssbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_f(&y_storage[1], &expected_storage[1], n, incy, 1.0e-6F, "offset window");
        ASSERT_EQ_FLT(a_storage[0], 50.0F, 1.0e-6F, "a guard before");
        ASSERT_EQ_FLT(a_storage[7], 52.0F, 1.0e-6F, "a guard after");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "x guard before");
        ASSERT_EQ_FLT(x_storage[4], 7.0F, 1.0e-6F, "x guard after");
        ASSERT_EQ_FLT(y_storage[0], -7.0F, 1.0e-6F, "y guard before");
        ASSERT_EQ_FLT(y_storage[4], 4.0F, 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_ssbmv_upper_respects_banded_storage();
    test_ssbmv_lower_supports_negative_strides();
    test_ssbmv_zero_alpha_scales_y_only();
    test_ssbmv_row_major_flips_uplo();
    test_ssbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_ssbmv_offset_windows_match_expected();
    print_test_summary("ssbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

