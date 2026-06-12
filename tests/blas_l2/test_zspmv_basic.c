#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return ((col * (col + 1)) / 2) + row;
    }

    return (col * n) - ((col * (col - 1)) / 2) + (row - col);
}

static double_complex symmetric_packed_entry(const double_complex *ap, int upper, int n, int row, int col) {
    int low = (row < col) ? row : col;
    int high = (row > col) ? row : col;

    if (upper) {
        return ap[packed_index(1, n, low, high)];
    }

    return ap[(low * n) - ((low * (low - 1)) / 2) + (high - low)];
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_complex_ieee_equal_d(double_complex actual, double_complex expected, const char *label) {
    ASSERT_TRUE(ieee_equal_complex_double(actual, expected, 0.0), label);
}

static void assert_vector_close_d(const double_complex *actual, const double_complex *expected, int n, int incy,
                                  double tol, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_d(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_spmv_expected_d(char uplo, int n, double_complex alpha, const double_complex *ap,
                                  const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double_complex sum = zc(0.0, 0.0);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_packed_entry(ap, upper, n, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_zspmv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("ZSPMV basic");
    TEST_CASE("cblas_zspmv: upper packed multiply is symmetric, not Hermitian");
    {
        double_complex ap[6] = {zc(3.0, 1.0), zc(1.0, 2.0), zc(4.0, -3.0), zc(-2.0, 1.5), zc(0.5, -0.25), zc(5.0, 2.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex y[3] = {zc(1.0, 2.0), zc(-2.0, 1.0), zc(0.5, -1.5)};
        double_complex expected[3];
        double_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_spmv_expected_d('U', 3, zc(1.5, -0.5), ap, x, 1, zc(-0.25, 0.75), expected, 1);

        hermitian_like[0] = (zc(-0.25, 0.75) * hermitian_like[0]) +
                            (zc(1.5, -0.5) * ((ap[0] * x[0]) + (ap[1] * x[1]) + (ap[3] * x[2])));
        hermitian_like[1] = (zc(-0.25, 0.75) * hermitian_like[1]) +
                            (zc(1.5, -0.5) * ((conj(ap[1]) * x[0]) + (ap[2] * x[1]) + (ap[4] * x[2])));
        hermitian_like[2] = (zc(-0.25, 0.75) * hermitian_like[2]) +
                            (zc(1.5, -0.5) * ((conj(ap[3]) * x[0]) + (conj(ap[4]) * x[1]) + (ap[5] * x[2])));

        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(1.5, -0.5), ap, x, 1, zc(-0.25, 0.75), y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper");
        ASSERT_TRUE(fabs(creal(expected[1] - hermitian_like[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1] - hermitian_like[1])) > 1.0e-12,
                    "ZSPMV must not conjugate mirrored packed entries");
    }
}

static void test_zspmv_lower_negative_strides(void) {
    TEST_CASE("cblas_zspmv: lower packed multiply supports negative strides");
    {
        double_complex ap[6] = {zc(2.0, 4.0),   zc(1.0, -2.0),  zc(3.0, 5.0),
                                zc(-1.5, 0.75), zc(0.25, -1.0), zc(6.0, 8.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex y[3] = {zc(1.0, -3.0), zc(2.0, 4.0), zc(-0.5, 1.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_spmv_expected_d('L', 3, zc(-0.5, 1.25), ap, x, -1, zc(0.5, -0.25), expected, -1);

        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(-0.5, 1.25), ap, x, -1, zc(0.5, -0.25), y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_zspmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zspmv: row-major matches flipped packed triangle");
    {
        double_complex x[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex y_col[3] = {zc(1.0, 1.0), zc(2.0, -1.0), zc(-3.0, 0.5)};
        double_complex y_row[3];
        double_complex ap_lower[6] = {zc(2.0, 7.0),  zc(1.0, 0.5),   zc(4.0, -6.0),
                                      zc(-1.0, 2.0), zc(3.0, -0.25), zc(5.0, 9.0)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(1.0, 0.25), ap_lower, x, 1, zc(0.0, 0.0), y_col, 1);
        cblas_zspmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, zc(1.0, 0.25), ap_lower, x, 1, zc(0.0, 0.0), y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_zspmv_zero_alpha_leaves_beta_scaled_y(void) {
    TEST_CASE("cblas_zspmv: zero alpha leaves only beta-scaled y");
    {
        double_complex ap[3] = {zc(1.0, 2.0), zc(-3.0, 0.5), zc(4.0, -1.0)};
        double_complex x[2] = {zc(2.0, 1.0), zc(-1.0, 3.0)};
        double_complex y[2] = {zc(-0.5, 2.0), zc(1.5, -1.0)};
        double_complex expected[2];

        memcpy(expected, y, sizeof(y));
        expected[0] *= zc(0.25, -0.5);
        expected[1] *= zc(0.25, -0.5);

        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, zc(0.0, 0.0), ap, x, 1, zc(0.25, -0.5), y, 1);
        assert_vector_close_d(y, expected, 2, 1, 1.0e-12, "zero alpha");
    }
}

static void test_zspmv_zero_dimension_noop(void) {
    TEST_CASE("cblas_zspmv: zero dimension quick return leaves y unchanged");
    {
        double_complex ap[3] = {zc(INFINITY, NAN), zc(NAN, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, zc(1.5, -0.5), ap, x, 1, zc(-0.25, 0.75), y, 1);
        assert_complex_ieee_equal_d(y[0], zc(NAN, -0.0), "zero-dimension y[0]");
        assert_complex_ieee_equal_d(y[1], zc(INFINITY, -INFINITY), "zero-dimension y[1]");
        assert_complex_ieee_equal_d(y[2], zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), "zero-dimension y[2]");
    }
}

static void test_zspmv_offset_subset_windows(void) {
    TEST_CASE("cblas_zspmv: offset subset uses only embedded packed, x, and y windows");
    {
        double_complex ap_storage[8] = {zc(90.0, 0.0), zc(3.0, 1.0),   zc(1.0, 2.0), zc(4.0, -3.0),
                                        zc(-2.0, 1.5), zc(0.5, -0.25), zc(5.0, 2.0), zc(80.0, 0.0)};
        double_complex x_storage[7] = {zc(95.0, 0.0), zc(1.0, -1.0),  zc(85.0, 0.0), zc(2.0, 0.5),
                                       zc(75.0, 0.0), zc(-0.25, 3.0), zc(65.0, 0.0)};
        double_complex y_storage[7] = {zc(50.0, 0.0), zc(1.0, 2.0),  zc(40.0, 0.0), zc(-2.0, 1.0),
                                       zc(30.0, 0.0), zc(0.5, -1.5), zc(20.0, 0.0)};
        double_complex expected_storage[7];
        double_complex original_ap_storage[8];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        memcpy(original_ap_storage, ap_storage, sizeof(ap_storage));
        apply_spmv_expected_d('U', 3, zc(1.5, -0.5), &ap_storage[1], &x_storage[1], 2, zc(-0.25, 0.75),
                              &expected_storage[1], 2);

        cblas_zspmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(1.5, -0.5), &ap_storage[1], &x_storage[1], 2, zc(-0.25, 0.75),
                    &y_storage[1], 2);
        assert_vector_close_d(&y_storage[1], &expected_storage[1], 3, 2, 1.0e-12, "offset-subset");
        assert_complex_close_d(ap_storage[0], original_ap_storage[0], 1.0e-12, "offset-subset guard ap[0]");
        assert_complex_close_d(ap_storage[7], original_ap_storage[7], 1.0e-12, "offset-subset guard ap[7]");
        assert_complex_close_d(y_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard y[0]");
        assert_complex_close_d(y_storage[2], expected_storage[2], 1.0e-12, "offset-subset guard y[2]");
        assert_complex_close_d(y_storage[4], expected_storage[4], 1.0e-12, "offset-subset guard y[4]");
        assert_complex_close_d(y_storage[6], expected_storage[6], 1.0e-12, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_zspmv_upper_is_symmetric_not_hermitian();
    test_zspmv_lower_negative_strides();
    test_zspmv_row_major_flips_uplo();
    test_zspmv_zero_alpha_leaves_beta_scaled_y();
    test_zspmv_zero_dimension_noop();
    test_zspmv_offset_subset_windows();
    print_test_summary("zspmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
