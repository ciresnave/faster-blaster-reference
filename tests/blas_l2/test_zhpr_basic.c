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

static void apply_hpr_expected_d(char uplo, int n, double alpha, const double_complex *x, int incx,
                                 double_complex *ap) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int col = 0; col < n; ++col) {
        int x_col_index = x_start + col * incx;
        double_complex x_col = x[x_col_index];
        double_complex scale = alpha * conj(x_col);
        int row_begin = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);
        int x_row_index = x_start + row_begin * incx;

        for (int row = row_begin; row <= row_end; ++row) {
            int index = packed_index(upper, n, row, col);
            double_complex update = x[x_row_index] * scale;

            if (row == col) {
                ap[index] = zc(creal(ap[index]) + creal(update), 0.0);
            } else {
                ap[index] += update;
            }
            x_row_index += incx;
        }
    }
}

static void test_zhpr_upper_real_diagonal(void) {
    TEST_SUITE("ZHPR basic");
    TEST_CASE("cblas_zhpr: upper packed update keeps diagonal real");
    {
        double_complex x[3] = {zc(1.0, 2.0), zc(-0.5, 1.5), zc(2.0, -1.0)};
        double_complex ap[6] = {zc(3.0, 7.0),  zc(1.0, -2.0), zc(4.0, -1.0),
                                zc(2.0, 0.25), zc(-3.0, 2.0), zc(5.0, -4.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr_expected_d('U', 3, 1.5, x, 1, expected);

        cblas_zhpr(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.5, x, 1, ap);

        assert_packed_close_d(ap, expected, 6, 1.0e-12, "upper");
        ASSERT_EQ_DBL(cimag(ap[0]), 0.0, 1.0e-14, "diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[2]), 0.0, 1.0e-14, "diag 1 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[5]), 0.0, 1.0e-14, "diag 2 imag cleared");
    }
}

static void test_zhpr_lower_negative_stride(void) {
    TEST_CASE("cblas_zhpr: lower packed update supports negative stride");
    {
        double_complex x[3] = {zc(2.0, -1.0), zc(-1.0, 0.5), zc(0.25, 3.0)};
        double_complex ap[6] = {zc(1.0, 3.0), zc(2.0, -1.0), zc(4.0, 5.0), zc(-0.5, 2.0), zc(1.5, -2.5), zc(6.0, -7.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr_expected_d('L', 3, 0.75, x, -1, expected);

        cblas_zhpr(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 0.75, x, -1, ap);

        assert_packed_close_d(ap, expected, 6, 1.0e-12, "lower neg stride");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 0, 0)]), 0.0, 1.0e-14, "lower diag 0 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 1, 1)]), 0.0, 1.0e-14, "lower diag 1 imag cleared");
        ASSERT_EQ_DBL(cimag(ap[packed_index(0, 3, 2, 2)]), 0.0, 1.0e-14, "lower diag 2 imag cleared");
    }
}

static void test_zhpr_row_major_flip(void) {
    TEST_CASE("cblas_zhpr: row-major matches flipped packed triangle");
    {
        double_complex x[2] = {zc(1.0, -1.0), zc(2.0, 0.5)};
        double_complex col_major_lower[3] = {zc(2.0, 4.0), zc(3.0, 1.0), zc(5.0, -3.0)};
        double_complex row_major_upper[3];

        memcpy(row_major_upper, col_major_lower, sizeof(col_major_lower));
        cblas_zhpr(CBLAS_COL_MAJOR, CBLAS_LOWER, 2, 2.0, x, 1, col_major_lower);
        cblas_zhpr(CBLAS_ROW_MAJOR, CBLAS_UPPER, 2, 2.0, x, 1, row_major_upper);

        assert_packed_close_d(row_major_upper, col_major_lower, 3, 1.0e-12, "row-major flip");
    }
}

static void test_zhpr_zero_dimension_noop(void) {
    TEST_CASE("cblas_zhpr: zero dimension quick return leaves packed matrix unchanged");
    {
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex ap[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zhpr(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 2.0, x, 1, ap);
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, original, 3, 0.0), "zero-dimension");
    }
}

static void test_zhpr_offset_subset_windows(void) {
    TEST_CASE("cblas_zhpr: offset subset uses only embedded x window and packed window");
    {
        double_complex ap_storage[8] = {zc(90.0, 0.0), zc(3.0, 7.0),  zc(1.0, -2.0), zc(4.0, -1.0),
                                        zc(2.0, 0.25), zc(-3.0, 2.0), zc(5.0, -4.0), zc(80.0, 0.0)};
        double_complex expected_storage[8];
        double_complex x_storage[7] = {zc(95.0, 0.0), zc(1.0, 2.0),  zc(85.0, 0.0), zc(-0.5, 1.5),
                                       zc(75.0, 0.0), zc(2.0, -1.0), zc(65.0, 0.0)};

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_hpr_expected_d('U', 3, 1.5, &x_storage[1], 2, &expected_storage[1]);

        cblas_zhpr(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1.5, &x_storage[1], 2, &ap_storage[1]);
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
    test_zhpr_upper_real_diagonal();
    test_zhpr_lower_negative_stride();
    test_zhpr_row_major_flip();
    test_zhpr_zero_dimension_noop();
    test_zhpr_offset_subset_windows();
    print_test_summary("zhpr basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
