#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex hermitian_banded_entry(const float_complex *a, int lda, int k, int upper, int row, int col) {
    if (row == col) {
        return upper ? fc(crealf(a[k + (col * lda)]), 0.0F) : fc(crealf(a[col * lda]), 0.0F);
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return conjf(a[(k + col - row) + (row * lda)]);
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return conjf(a[(col - row) + (row * lda)]);
        }
    }

    return fc(0.0F, 0.0F);
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_vector_close_f(const float_complex *actual, const float_complex *expected, int n, int incy,
                                  float tol, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_f(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_hbmv_expected_f(char uplo, int n, int k, float_complex alpha, const float_complex *a, int lda,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += hermitian_banded_entry(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_chbmv_upper_ignores_imag_diagonal(void) {
    TEST_SUITE("CHBMV basic");
    TEST_CASE("cblas_chbmv: upper Hermitian banded multiply ignores imaginary diagonal");
    {
        float_complex a[6] = {fc(0.0F, 0.0F), fc(1.0F, 2.0F),  fc(0.5F, -1.5F),
                              fc(3.0F, 9.0F), fc(4.0F, -8.0F), fc(5.0F, 7.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex y[3] = {fc(1.0F, 2.0F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_f('U', 3, 1, fc(1.5F, -0.5F), a, 2, x, 1, fc(-0.25F, 0.75F), expected, 1);

        cblas_chbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, fc(1.5F, -0.5F), a, 2, x, 1, fc(-0.25F, 0.75F), y, 1);
        assert_vector_close_f(y, expected, 3, 1, 1.0e-5F, "upper");
    }
}

static void test_chbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_chbmv: lower Hermitian banded multiply supports negative strides");
    {
        float_complex a[6] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F), fc(3.0F, 5.0F),
                              fc(-1.5F, 0.75F), fc(6.0F, 8.0F),  fc(0.0F, 0.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(1.0F, -3.0F), fc(2.0F, 4.0F), fc(-0.5F, 1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hbmv_expected_f('L', 3, 1, fc(-0.5F, 1.25F), a, 2, x, -1, fc(0.5F, -0.25F), expected, -1);

        cblas_chbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, fc(-0.5F, 1.25F), a, 2, x, -1, fc(0.5F, -0.25F), y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_chbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_chbmv: row-major matches flipped uplo");
    {
        float_complex x[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex y_col[3] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F)};
        float_complex y_row[3];
        float_complex a_lower[6] = {fc(2.0F, 7.0F),  fc(1.0F, 0.5F), fc(4.0F, -6.0F),
                                    fc(-1.0F, 2.0F), fc(5.0F, 9.0F), fc(0.0F, 0.0F)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_chbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, fc(1.0F, 0.25F), a_lower, 2, x, 1, fc(0.0F, 0.0F), y_col, 1);
        cblas_chbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, fc(1.0F, 0.25F), a_lower, 2, x, 1, fc(0.0F, 0.0F), y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_chbmv_upper_ignores_imag_diagonal();
    test_chbmv_lower_negative_strides();
    test_chbmv_row_major_flips_uplo();
    print_test_summary("chbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
