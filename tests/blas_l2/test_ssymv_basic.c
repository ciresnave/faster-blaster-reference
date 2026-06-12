
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float symmetric_matrix_entry_f(const float *a, int lda, int lower, int row, int col) {
    if (lower) {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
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

static void apply_symv_expected_f(char uplo, int n, float alpha, const float *a, int lda, const float *x, int incx,
                                  float beta, float *y, int incy) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_matrix_entry_f(a, lda, lower, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_ssymv_upper_respects_symmetric_storage(void) {
    TEST_SUITE("SSYMV basic");
    TEST_CASE("cblas_ssymv: upper path respects symmetric storage");
    {
        float a[9] = {2.0F, 10.0F, 11.0F, 1.0F, 3.0F, 12.0F, -2.0F, 0.5F, 4.0F};
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y[3] = {0.5F, -1.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_f('U', 3, 1.25F, a, 3, x, 1, -0.5F, expected, 1);

        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25F, a, 3, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "upper");
    }
}

static void test_ssymv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_ssymv: lower path supports negative strides");
    {
        float a[9] = {2.0F, 1.0F, -1.5F, 13.0F, 3.0F, 0.25F, 14.0F, 15.0F, 4.0F};
        float x[3] = {3.0F, -1.5F, 0.75F};
        float y[3] = {1.0F, -2.0F, 0.25F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_f('L', 3, -1.25F, a, 3, x, -1, 0.25F, expected, -1);

        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25F, a, 3, x, -1, 0.25F, y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-6F, "lower neg stride");
    }
}

static void test_ssymv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_ssymv: zero alpha leaves only beta-scaled y");
    {
        float a[4] = {2.0F, 10.0F, 1.0F, 3.0F};
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_f('U', 2, 0.0F, a, 2, x, 1, -0.5F, expected, 1);

        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, a, 2, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_ssymv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_ssymv: row-major matches flipped uplo");
    {
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y_col[3] = {0.5F, -1.0F, 2.0F};
        float y_row[3];
        float a_lower[9] = {2.0F, 1.0F, -1.5F, 16.0F, 3.0F, 0.25F, 17.0F, 18.0F, 4.0F};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75F, a_lower, 3, x, 1, -0.5F, y_col, 1);
        cblas_ssymv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 0.75F, a_lower, 3, x, 1, -0.5F, y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-6F, "row-major flip");
    }
}

static void test_ssymv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_ssymv: zero dimension quick return leaves y unchanged");
    {
        float alpha = 1.25F;
        float beta = -0.5F;
        float a[1] = {INFINITY};
        float x[2] = {NAN, INFINITY};
        float y[3] = {NAN, -0.0F, INFINITY};
        float expected[3] = {NAN, -0.0F, INFINITY};

        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, a, 1, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "zero-dimension y unchanged");
    }
}

static void test_ssymv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_ssymv: offset x/y and embedded symmetric matrix window match expected result");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        float alpha = -1.25F;
        float beta = 0.25F;
        float a_storage[12] = {50.0F, 0.0F, 1.0F, 51.0F, 52.0F, 2.0F, 3.0F, 53.0F, 54.0F, 10.0F, 4.0F, 55.0F};
        float x_storage[5] = {-9.0F, 3.0F, 8.0F, -1.5F, 7.0F};
        float y_storage[5] = {-7.0F, 1.0F, 5.0F, -2.0F, 4.0F};
        float expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_symv_expected_f('U', n, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_ssymv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_f(&y_storage[1], &expected_storage[1], n, incy, 1.0e-6F, "offset window");
        ASSERT_EQ_FLT(a_storage[0], 50.0F, 1.0e-6F, "a guard 0");
        ASSERT_EQ_FLT(a_storage[3], 51.0F, 1.0e-6F, "a guard 3");
        ASSERT_EQ_FLT(a_storage[4], 52.0F, 1.0e-6F, "a guard 4");
        ASSERT_EQ_FLT(a_storage[7], 53.0F, 1.0e-6F, "a guard 7");
        ASSERT_EQ_FLT(a_storage[8], 54.0F, 1.0e-6F, "a guard 8");
        ASSERT_EQ_FLT(a_storage[11], 55.0F, 1.0e-6F, "a guard 11");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "x guard before");
        ASSERT_EQ_FLT(x_storage[4], 7.0F, 1.0e-6F, "x guard after");
        ASSERT_EQ_FLT(y_storage[0], -7.0F, 1.0e-6F, "y guard before");
        ASSERT_EQ_FLT(y_storage[4], 4.0F, 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_ssymv_upper_respects_symmetric_storage();
    test_ssymv_lower_supports_negative_strides();
    test_ssymv_zero_alpha_scales_y_only();
    test_ssymv_row_major_flips_uplo();
    test_ssymv_zero_dimension_quick_return_leaves_y_unchanged();
    test_ssymv_offset_windows_match_expected();
    print_test_summary("ssymv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

