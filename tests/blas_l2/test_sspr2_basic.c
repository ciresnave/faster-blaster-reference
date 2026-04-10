
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static void assert_packed_close_f(const float *actual, const float *expected, int count, float tol,
                                  const char *prefix) {
    for (int index = 0; index < count; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, index);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, label);
    }
}

static void apply_spr2_expected_f(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy,
                                  float *ap) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int kk = 0;

    if (uplo == 'U' || uplo == 'u') {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row <= col; ++row) {
                ap[kk++] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                            (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
            }
        }
    } else {
        for (int col = 0; col < n; ++col) {
            for (int row = col; row < n; ++row) {
                ap[kk++] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                            (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
            }
        }
    }
}

static void test_sspr2_upper_packed_update(void) {
    TEST_SUITE("SSPR2 basic");
    TEST_CASE("cblas_sspr2: upper packed update matches symmetric rank-2 expansion");
    {
        float ap[6] = {1.0F, 2.0F, 3.0F, -4.0F, 0.75F, 5.0F};
        float expected[6];
        float x[3] = {1.0F, -0.5F, 2.5F};
        float y[3] = {-1.5F, 2.0F, 0.75F};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_f('U', 3, 0.75F, x, 1, y, 1, expected);

        cblas_sspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 0.75F, x, 1, y, 1, ap);
        assert_packed_close_f(ap, expected, 6, 1.0e-6F, "upper packed");
    }
}

static void test_sspr2_lower_negative_strides(void) {
    TEST_CASE("cblas_sspr2: lower packed update supports negative strides");
    {
        float ap[6] = {2.0F, 1.0F, -2.0F, 4.0F, 0.25F, 6.0F};
        float expected[6];
        float x[3] = {3.0F, -2.0F, 1.0F};
        float y[3] = {-0.5F, 2.25F, 0.75F};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_f('L', 3, -1.25F, x, -1, y, -1, expected);

        cblas_sspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.25F, x, -1, y, -1, ap);
        assert_packed_close_f(ap, expected, 6, 1.0e-6F, "lower neg stride");
    }
}

static void test_sspr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_sspr2: row-major packed update matches flipped uplo");
    {
        float ap_col[6] = {2.0F, 1.5F, 3.0F, -1.0F, 0.5F, 4.0F};
        float ap_row[6];
        float x[3] = {0.5F, -1.5F, 3.0F};
        float y[3] = {-2.0F, 1.25F, 0.5F};

        memcpy(ap_row, ap_col, sizeof(ap_col));
        cblas_sspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1.25F, x, 1, y, 1, ap_col);
        cblas_sspr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1.25F, x, 1, y, 1, ap_row);
        assert_packed_close_f(ap_row, ap_col, 6, 1.0e-6F, "row-major flip");
    }
}

static void test_sspr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_sspr2: zero alpha leaves packed matrix unchanged");
    {
        float ap[3] = {1.0F, -3.0F, 4.0F};
        float original[3];
        float x[2] = {2.0F, -1.0F};
        float y[2] = {-0.5F, 1.5F};

        memcpy(original, ap, sizeof(ap));
        cblas_sspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, x, 1, y, 1, ap);
        assert_packed_close_f(ap, original, 3, 1.0e-6F, "zero alpha");
    }
}

int main(void) {
    srand(42);
    test_sspr2_upper_packed_update();
    test_sspr2_lower_negative_strides();
    test_sspr2_row_major_flips_uplo();
    test_sspr2_zero_alpha_noop();
    print_test_summary("sspr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

