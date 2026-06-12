
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }
    return ((col * n) - ((col * (col - 1)) / 2)) + (row - col);
}

static float symmetric_packed_entry_f(const float *ap, int upper, int n, int row, int col) {
    int lo = (row <= col) ? row : col;
    int hi = (row <= col) ? col : row;
    return upper ? ap[packed_index(1, n, lo, hi)] : ap[packed_index(0, n, hi, lo)];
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

static void apply_shpmv_expected(char uplo, int n, float alpha, const float *ap, const float *x, int incx, float beta,
                                 float *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry_f(ap, upper, n, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_shpmv_upper_respects_packed_storage(void) {
    TEST_SUITE("SHPMV basic");
    TEST_CASE("cblas_shpmv: upper packed storage matches dense symmetric multiply");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -2.0F, 0.5F, 4.0F};
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y[3] = {0.5F, -1.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_shpmv_expected('U', 3, 1.25F, ap, x, 1, -0.5F, expected, 1);

        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25F, ap, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "upper");
    }
}

static void test_shpmv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_shpmv: lower packed storage supports negative strides");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -1.5F, 0.25F, 4.0F};
        float x[3] = {3.0F, -1.5F, 0.75F};
        float y[3] = {1.0F, -2.0F, 0.25F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_shpmv_expected('L', 3, -1.25F, ap, x, -1, 0.25F, expected, -1);

        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25F, ap, x, -1, 0.25F, y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-6F, "lower neg stride");
    }
}

static void test_shpmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_shpmv: zero alpha leaves only beta-scaled y");
    {
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_shpmv_expected('U', 2, 0.0F, ap, x, 1, -0.5F, expected, 1);

        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, ap, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_shpmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_shpmv: row-major matches flipped packed triangle");
    {
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y_col[3] = {0.5F, -1.0F, 2.0F};
        float y_row[3];
        float ap_lower[6] = {2.0F, 1.0F, 3.0F, -1.5F, 0.25F, 4.0F};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75F, ap_lower, x, 1, -0.5F, y_col, 1);
        cblas_shpmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 0.75F, ap_lower, x, 1, -0.5F, y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-6F, "row-major flip");
    }
}

static void test_shpmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_shpmv: zero dimension quick return leaves y unchanged");
    {
        float ap[2] = {INFINITY, NAN};
        float x[2] = {NAN, INFINITY};
        float y[3] = {NAN, -0.0F, INFINITY};
        float expected[3] = {NAN, -0.0F, INFINITY};

        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1.25F, ap, x, 1, -0.5F, y, 1);
        ASSERT_TRUE(compare_float_array_ieee(y, expected, 3, 0.0F), "zero-dimension y unchanged");
    }
}

static void test_shpmv_offset_subset_windows(void) {
    TEST_CASE("cblas_shpmv: offset subset uses only embedded x and y windows");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -2.0F, 0.5F, 4.0F};
        float x_storage[7] = {90.0F, 1.0F, 80.0F, -2.0F, 70.0F, 0.25F, 60.0F};
        float y_storage[7] = {50.0F, 0.5F, 40.0F, -1.0F, 30.0F, 2.0F, 20.0F};
        float expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_shpmv_expected('U', 3, 1.25F, ap, &x_storage[1], 2, -0.5F, &expected_storage[1], 2);

        cblas_shpmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25F, ap, &x_storage[1], 2, -0.5F, &y_storage[1], 2);
        assert_vector_close_f(&y_storage[1], &expected_storage[1], 3, 2, 1.0e-6F, "offset-subset");
        ASSERT_EQ_FLT(y_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard y[0]");
        ASSERT_EQ_FLT(y_storage[2], expected_storage[2], 1.0e-6F, "offset-subset guard y[2]");
        ASSERT_EQ_FLT(y_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard y[4]");
        ASSERT_EQ_FLT(y_storage[6], expected_storage[6], 1.0e-6F, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_shpmv_upper_respects_packed_storage();
    test_shpmv_lower_supports_negative_strides();
    test_shpmv_zero_alpha_scales_y_only();
    test_shpmv_row_major_flips_uplo();
    test_shpmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_shpmv_offset_subset_windows();
    print_test_summary("shpmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

