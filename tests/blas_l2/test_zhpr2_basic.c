#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return (col * (col + 1)) / 2 + row;
    }
    return col * n - (col * (col - 1)) / 2 + (row - col);
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_packed_close_d(const double_complex *actual, const double_complex *expected, int count, double tol,
                                  const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, i);
        assert_complex_close_d(actual[i], expected[i], tol, label);
    }
}

static void apply_hpr2_expected_d(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *ap) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int x_col_index = x_start + col * incx;
        int y_col_index = y_start + col * incy;
        int row_begin = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);
        int x_row_index = x_start + row_begin * incx;
        int y_row_index = y_start + row_begin * incy;
        double_complex x_col = x[x_col_index];
        double_complex y_col = y[y_col_index];

        for (int row = row_begin; row <= row_end; ++row) {
            int index = packed_index(upper, n, row, col);
            double_complex update = alpha * x[x_row_index] * conj(y_col) + conj(alpha) * y[y_row_index] * conj(x_col);

            if (row == col) {
                ap[index] = zc(creal(ap[index]) + creal(update), 0.0);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
            y_row_index += incy;
        }
    }
}

static void apply_wrong_hpr2_expected_d(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                        const double_complex *y, int incy, double_complex *ap) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int x_col_index = x_start + col * incx;
        int y_col_index = y_start + col * incy;
        int row_begin = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);
        int x_row_index = x_start + row_begin * incx;
        int y_row_index = y_start + row_begin * incy;
        double_complex x_col = x[x_col_index];
        double_complex y_col = y[y_col_index];

        for (int row = row_begin; row <= row_end; ++row) {
            int index = packed_index(upper, n, row, col);
            double_complex update = alpha * x_col * y[y_row_index] + conj(alpha) * y_col * x[x_row_index];

            if (row == col) {
                ap[index] = zc(creal(ap[index]) + creal(update), 0.0);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
            y_row_index += incy;
        }
    }
}

static void test_zhpr2_upper_conjugation_and_diagonal(void) {
    TEST_SUITE("ZHPR2 basic");
    TEST_CASE("cblas_zhpr2: upper packed update uses Hermitian conjugation");
    {
        double_complex alpha = zc(1.0, 2.0);
        double_complex x[2] = {zc(1.0, -1.0), zc(2.0, 0.5)};
        double_complex y[2] = {zc(-0.5, 1.0), zc(3.0, -2.0)};
        double_complex ap[3] = {zc(2.0, 5.0), zc(8.0, 3.0), zc(6.0, -7.0)};
        double_complex expected[3];
        double_complex wrong_expected[3];

        memcpy(expected, ap, sizeof(ap));
        memcpy(wrong_expected, ap, sizeof(ap));
        apply_hpr2_expected_d('U', 2, alpha, x, 1, y, 1, expected);
        apply_wrong_hpr2_expected_d('U', 2, alpha, x, 1, y, 1, wrong_expected);

        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_packed_close_d(ap, expected, 3, 1.0e-12, "upper");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-14, "diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[2]), 0.0, 1.0e-14, "diag 1 imag cleared");
        ASSERT_TRUE(fabs(creal(expected[1]) - creal(wrong_expected[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1]) - cimag(wrong_expected[1])) > 1.0e-12,
                    "Hermitian conjugation changes packed off-diagonal result");
    }
}

static void test_zhpr2_lower_negative_stride(void) {
    TEST_CASE("cblas_zhpr2: lower packed update supports negative strides");
    {
        double_complex alpha = zc(-0.75, 0.5);
        double_complex x[3] = {zc(2.0, -1.0), zc(-1.0, 0.25), zc(0.5, 1.5)};
        double_complex y[3] = {zc(1.5, 0.5), zc(-2.0, -1.0), zc(3.0, 0.25)};
        double_complex ap[6] = {zc(1.0, 3.0), zc(2.0, -1.0), zc(4.0, 5.0), zc(-3.0, 2.0), zc(6.0, -4.0), zc(5.0, -6.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_d('L', 3, alpha, x, -1, y, -1, expected);

        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, ap);

        assert_packed_close_d(ap, expected, 6, 1.0e-12, "lower neg stride");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 0, 0)]), 0.0, 1.0e-14, "lower diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 1, 1)]), 0.0, 1.0e-14, "lower diag 1 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 2, 2)]), 0.0, 1.0e-14, "lower diag 2 imag cleared");
    }
}

static void test_zhpr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_zhpr2: zero alpha is a no-op");
    {
        double_complex alpha = zc(0.0, 0.0);
        double_complex x[2] = {zc(1.0, 2.0), zc(3.0, 4.0)};
        double_complex y[2] = {zc(-1.0, 1.0), zc(2.0, -2.0)};
        double_complex ap[3] = {zc(1.0, 2.0), zc(3.0, 4.0), zc(7.0, 8.0)};
        double_complex expected[3];

        memcpy(expected, ap, sizeof(ap));
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);
        assert_packed_close_d(ap, expected, 3, 0.0, "zero alpha");
    }
}

static void test_zhpr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zhpr2: row-major packed update matches flipped uplo");
    {
        double_complex alpha = zc(1.25, -0.75);
        double_complex x[3] = {zc(1.0, -2.0), zc(0.5, 1.5), zc(-3.0, 0.25)};
        double_complex y[3] = {zc(-0.5, 1.0), zc(2.0, -1.5), zc(0.75, 2.5)};
        double_complex ap_col[6] = {zc(1.0, 4.0),  zc(-2.0, 1.0), zc(5.0, -3.0),
                                    zc(0.5, -2.5), zc(3.0, 6.0),  zc(-1.0, 5.0)};
        double_complex ap_row[6];

        memcpy(ap_row, ap_col, sizeof(ap_col));

        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, 1, y, 1, ap_col);
        cblas_zhpr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, alpha, x, 1, y, 1, ap_row);

        assert_packed_close_d(ap_row, ap_col, 6, 1.0e-12, "row-major");
        ASSERT_EQ_DBL(cimag(ap_row[packed_index(0, 3, 0, 0)]), 0.0, 1.0e-14, "row-major diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap_row[packed_index(0, 3, 1, 1)]), 0.0, 1.0e-14, "row-major diag 1 imag cleared");
        ASSERT_EQ_DBL(cimag(ap_row[packed_index(0, 3, 2, 2)]), 0.0, 1.0e-14, "row-major diag 2 imag cleared");
    }
}

static void test_zhpr2_zero_dimension_noop(void) {
    TEST_CASE("cblas_zhpr2: zero dimension quick return leaves packed matrix unchanged");
    {
        double_complex alpha = zc(1.0, 2.0);
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[2] = {zc(-INFINITY, NAN), zc(NAN, INFINITY)};
        double_complex ap[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, ap);
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, original, 3, 0.0), "zero-dimension");
    }
}

static void test_zhpr2_offset_subset_windows(void) {
    TEST_CASE("cblas_zhpr2: offset subset uses only embedded x/y windows and packed window");
    {
        double_complex alpha = zc(1.0, 2.0);
        double_complex ap_storage[8] = {zc(90.0, 0.0), zc(2.0, 5.0),  zc(8.0, 3.0), zc(6.0, -7.0),
                                        zc(-3.0, 2.0), zc(4.0, -1.0), zc(5.0, 6.0), zc(80.0, 0.0)};
        double_complex expected_storage[8];
        double_complex x_storage[7] = {zc(95.0, 0.0), zc(1.0, -1.0),  zc(85.0, 0.0), zc(2.0, 0.5),
                                       zc(75.0, 0.0), zc(-0.25, 1.5), zc(65.0, 0.0)};
        double_complex y_storage[7] = {zc(96.0, 0.0), zc(-0.5, 1.0),  zc(86.0, 0.0), zc(3.0, -2.0),
                                       zc(76.0, 0.0), zc(0.75, 0.25), zc(66.0, 0.0)};

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_hpr2_expected_d('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &expected_storage[1]);

        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &ap_storage[1]);
        assert_packed_close_d(&ap_storage[1], &expected_storage[1], 6, 1.0e-12, "offset-subset");
        ASSERT_EQ_DBL(cimag(ap_storage[1]), 0.0, 1.0e-14, "offset-subset diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap_storage[3]), 0.0, 1.0e-14, "offset-subset diag 1 imag cleared");
        ASSERT_EQ_DBL(cimag(ap_storage[6]), 0.0, 1.0e-14, "offset-subset diag 2 imag cleared");
        assert_complex_close_d(ap_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard ap[0]");
        assert_complex_close_d(ap_storage[7], expected_storage[7], 1.0e-12, "offset-subset guard ap[7]");
    }
}

int main(void) {
    srand(42);
    test_zhpr2_upper_conjugation_and_diagonal();
    test_zhpr2_lower_negative_stride();
    test_zhpr2_zero_alpha_noop();
    test_zhpr2_row_major_flips_uplo();
    test_zhpr2_zero_dimension_noop();
    test_zhpr2_offset_subset_windows();
    print_test_summary("zhpr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
