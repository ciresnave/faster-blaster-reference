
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

    if (row <= col) {
        return upper ? ap[packed_index(1, n, lo, hi)] : ap[packed_index(0, n, hi, lo)];
    }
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

static void apply_spmv_expected_f(char uplo, int n, float alpha, const float *ap, const float *x, int incx, float beta,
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

static void test_sspmv_upper_respects_packed_storage(void) {
    TEST_SUITE("SSPMV basic");
    TEST_CASE("cblas_sspmv: upper packed storage matches dense symmetric multiply");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -2.0F, 0.5F, 4.0F};
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y[3] = {0.5F, -1.0F, 2.0F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_f('U', 3, 1.25F, ap, x, 1, -0.5F, expected, 1);

        cblas_sspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.25F, ap, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-6F, "upper");
    }
}

static void test_sspmv_lower_supports_negative_strides(void) {
    TEST_CASE("cblas_sspmv: lower packed storage supports negative strides");
    {
        float ap[6] = {2.0F, 1.0F, 3.0F, -1.5F, 0.25F, 4.0F};
        float x[3] = {3.0F, -1.5F, 0.75F};
        float y[3] = {1.0F, -2.0F, 0.25F};
        float expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_f('L', 3, -1.25F, ap, x, -1, 0.25F, expected, -1);

        cblas_sspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25F, ap, x, -1, 0.25F, y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-6F, "lower neg stride");
    }
}

static void test_sspmv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_sspmv: zero alpha leaves only beta-scaled y");
    {
        float ap[3] = {2.0F, 1.0F, 3.0F};
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};
        float expected[2];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_f('U', 2, 0.0F, ap, x, 1, -0.5F, expected, 1);

        cblas_sspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, ap, x, 1, -0.5F, y, 1);
        assert_vector_close_f(y, expected, 2, 1, 1.0e-6F, "zero alpha");
    }
}

static void test_sspmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_sspmv: row-major matches flipped packed triangle");
    {
        float x[3] = {1.0F, -2.0F, 0.25F};
        float y_col[3] = {0.5F, -1.0F, 2.0F};
        float y_row[3];
        float ap_lower[6] = {2.0F, 1.0F, 3.0F, -1.5F, 0.25F, 4.0F};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_sspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75F, ap_lower, x, 1, -0.5F, y_col, 1);
        cblas_sspmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 0.75F, ap_lower, x, 1, -0.5F, y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-6F, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_sspmv_upper_respects_packed_storage();
    test_sspmv_lower_supports_negative_strides();
    test_sspmv_zero_alpha_scales_y_only();
    test_sspmv_row_major_flips_uplo();
    print_test_summary("sspmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

