
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static void assert_stored_triangle_close_f(const float *actual, const float *expected, int n, int lda, int lower,
                                           float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void apply_syr2_expected_f(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy,
                                  float *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (col * lda)] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                                    (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
        }
    }
}

static void test_ssyr2_upper_updates_stored_triangle(void) {
    TEST_SUITE("SSYR2 basic");
    TEST_CASE("cblas_ssyr2: upper update modifies only the stored symmetric triangle");
    {
        float a[9] = {1.0F, 50.0F, 51.0F, 2.0F, 3.0F, 52.0F, -4.0F, 0.75F, 5.0F};
        float expected[9];
        float x[3] = {1.0F, -0.5F, 2.5F};
        float y[3] = {-1.5F, 2.0F, 0.75F};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_f('U', 3, 0.75F, x, 1, y, 1, expected, 3);

        cblas_ssyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 0.75F, x, 1, y, 1, a, 3);
        assert_stored_triangle_close_f(a, expected, 3, 3, 0, 1.0e-6F, "upper update");
    }
}

static void test_ssyr2_lower_negative_strides(void) {
    TEST_CASE("cblas_ssyr2: lower update supports negative strides");
    {
        float a[9] = {2.0F, 1.0F, -2.0F, 60.0F, 4.0F, 0.25F, 61.0F, 62.0F, 6.0F};
        float expected[9];
        float x[3] = {3.0F, -2.0F, 1.0F};
        float y[3] = {-0.5F, 2.25F, 0.75F};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_f('L', 3, -1.0F, x, -1, y, -1, expected, 3);

        cblas_ssyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.0F, x, -1, y, -1, a, 3);
        assert_stored_triangle_close_f(a, expected, 3, 3, 1, 1.0e-6F, "lower neg stride");
    }
}

static void test_ssyr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_ssyr2: row-major matches flipped uplo");
    {
        float a_col[9] = {2.0F, 1.5F, -1.0F, 70.0F, 3.0F, 0.5F, 71.0F, 72.0F, 4.0F};
        float a_row[9];
        float x[3] = {0.5F, -1.5F, 3.0F};
        float y[3] = {-2.0F, 1.25F, 0.5F};

        memcpy(a_row, a_col, sizeof(a_col));
        cblas_ssyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1.25F, x, 1, y, 1, a_col, 3);
        cblas_ssyr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1.25F, x, 1, y, 1, a_row, 3);
        assert_stored_triangle_close_f(a_row, a_col, 3, 3, 1, 1.0e-6F, "row-major flip");
    }
}

static void test_ssyr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_ssyr2: zero alpha leaves matrix unchanged");
    {
        float a[4] = {1.0F, 80.0F, -3.0F, 4.0F};
        float original[4];
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};

        memcpy(original, a, sizeof(a));
        cblas_ssyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, x, 1, y, 1, a, 2);
        assert_stored_triangle_close_f(a, original, 2, 2, 0, 1.0e-6F, "zero alpha");
    }
}

int main(void) {
    srand(42);
    test_ssyr2_upper_updates_stored_triangle();
    test_ssyr2_lower_negative_strides();
    test_ssyr2_row_major_flips_uplo();
    test_ssyr2_zero_alpha_noop();
    print_test_summary("ssyr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

