#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

extern void cblas_zspr2(int layout, int uplo, int n, double_complex alpha, const double_complex *x, int incx,
                        const double_complex *y, int incy, double_complex *ap);

static double_complex zc(double real, double imag) {
    return cset(real, imag);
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
    for (int index = 0; index < count; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, index);
        assert_complex_close_d(actual[index], expected[index], tol, label);
    }
}

static void apply_spr2_expected_d(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *ap) {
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

static void test_zspr2_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("ZSPR2 basic");
    TEST_CASE("cblas_zspr2: upper packed update is symmetric, not Hermitian");
    {
        double_complex ap[6] = {zc(1.0, 0.5),  zc(2.0, -1.0),  zc(3.0, 1.25),
                                zc(-4.0, 2.0), zc(0.75, -0.5), zc(5.0, -2.0)};
        double_complex expected[6];
        double_complex hermitian_like[6];
        double_complex x[3] = {zc(1.0, 2.0), zc(-0.5, 3.0), zc(2.5, -1.0)};
        double_complex y[3] = {zc(-1.5, 0.5), zc(2.0, -0.25), zc(0.75, 1.5)};

        memcpy(expected, ap, sizeof(ap));
        memcpy(hermitian_like, ap, sizeof(ap));
        apply_spr2_expected_d('U', 3, zc(0.75, -0.5), x, 1, y, 1, expected);

        hermitian_like[0] += (zc(0.75, -0.5) * x[0] * conj(y[0])) + (zc(0.75, -0.5) * y[0] * conj(x[0]));
        hermitian_like[1] += (zc(0.75, -0.5) * x[0] * conj(y[1])) + (zc(0.75, -0.5) * y[0] * conj(x[1]));
        hermitian_like[2] += (zc(0.75, -0.5) * x[1] * conj(y[1])) + (zc(0.75, -0.5) * y[1] * conj(x[1]));
        hermitian_like[3] += (zc(0.75, -0.5) * x[0] * conj(y[2])) + (zc(0.75, -0.5) * y[0] * conj(x[2]));
        hermitian_like[4] += (zc(0.75, -0.5) * x[1] * conj(y[2])) + (zc(0.75, -0.5) * y[1] * conj(x[2]));
        hermitian_like[5] += (zc(0.75, -0.5) * x[2] * conj(y[2])) + (zc(0.75, -0.5) * y[2] * conj(x[2]));

        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(0.75, -0.5), x, 1, y, 1, ap);

        assert_packed_close_d(ap, expected, 6, 1.0e-12, "upper packed");
        ASSERT_TRUE(fabs(creal(expected[1] - hermitian_like[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1] - hermitian_like[1])) > 1.0e-12,
                    "ZSPR2 must not conjugate mirrored factors or alpha");
    }
}

static void test_zspr2_lower_negative_strides(void) {
    TEST_CASE("cblas_zspr2: lower packed update supports negative strides");
    {
        double_complex ap[6] = {zc(2.0, -1.0), zc(1.0, 3.0), zc(-2.0, 1.0), zc(4.0, 0.5), zc(0.25, -2.0), zc(6.0, 1.5)};
        double_complex expected[6];
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.25), zc(1.0, 2.0)};
        double_complex y[3] = {zc(-0.5, 1.5), zc(2.25, -1.0), zc(0.75, 0.5)};

        memcpy(expected, ap, sizeof(ap));
        apply_spr2_expected_d('L', 3, zc(-1.0, 0.5), x, -1, y, -1, expected);

        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(-1.0, 0.5), x, -1, y, -1, ap);
        assert_packed_close_d(ap, expected, 6, 1.0e-12, "lower neg stride");
    }
}

static void test_zspr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zspr2: row-major packed update matches flipped uplo");
    {
        double_complex ap_col[6] = {zc(2.0, 1.0),  zc(1.5, -0.25), zc(3.0, -1.5),
                                    zc(-1.0, 2.0), zc(0.5, 1.0),   zc(4.0, 0.75)};
        double_complex ap_row[6];
        double_complex x[3] = {zc(0.5, 1.0), zc(-1.5, 2.0), zc(3.0, -0.5)};
        double_complex y[3] = {zc(-2.0, 0.75), zc(1.25, -1.5), zc(0.5, 2.5)};

        memcpy(ap_row, ap_col, sizeof(ap_col));
        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(1.25, -0.75), x, 1, y, 1, ap_col);
        cblas_zspr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, zc(1.25, -0.75), x, 1, y, 1, ap_row);
        assert_packed_close_d(ap_row, ap_col, 6, 1.0e-12, "row-major flip");
    }
}

static void test_zspr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_zspr2: zero alpha leaves packed matrix unchanged");
    {
        double_complex ap[3] = {zc(1.0, 2.0), zc(-3.0, 0.5), zc(4.0, -1.0)};
        double_complex original[3];
        double_complex x[2] = {zc(2.0, 1.0), zc(-1.0, 3.0)};
        double_complex y[2] = {zc(-0.5, 2.0), zc(1.5, -1.0)};

        memcpy(original, ap, sizeof(ap));
        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, zc(0.0, 0.0), x, 1, y, 1, ap);
        assert_packed_close_d(ap, original, 3, 1.0e-12, "zero alpha");
    }
}

static void test_zspr2_zero_dimension_noop(void) {
    TEST_CASE("cblas_zspr2: zero dimension leaves packed matrix unchanged");
    {
        double_complex ap[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[2] = {zc(-INFINITY, NAN), zc(NAN, INFINITY)};

        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, zc(0.75, -0.5), x, 1, y, 1, ap);
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, original, 3, 0.0), "zero-dimension");
    }
}

static void test_zspr2_offset_subset_windows(void) {
    TEST_CASE("cblas_zspr2: offset subset uses only embedded x/y windows and packed window");
    {
        double_complex ap_storage[8] = {zc(90.0, 0.0), zc(1.0, 0.5),   zc(2.0, -1.0), zc(3.0, 1.25),
                                        zc(-4.0, 2.0), zc(0.75, -0.5), zc(5.0, -2.0), zc(80.0, 0.0)};
        double_complex expected_storage[8];
        double_complex x_storage[7] = {zc(95.0, 0.0), zc(1.0, 2.0),  zc(85.0, 0.0), zc(-0.5, 3.0),
                                       zc(75.0, 0.0), zc(2.5, -1.0), zc(65.0, 0.0)};
        double_complex y_storage[7] = {zc(96.0, 0.0), zc(-1.5, 0.5), zc(86.0, 0.0), zc(2.0, -0.25),
                                       zc(76.0, 0.0), zc(0.75, 1.5), zc(66.0, 0.0)};

        memcpy(expected_storage, ap_storage, sizeof(ap_storage));
        apply_spr2_expected_d('U', 3, zc(0.75, -0.5), &x_storage[1], 2, &y_storage[1], 2, &expected_storage[1]);

        cblas_zspr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(0.75, -0.5), &x_storage[1], 2, &y_storage[1], 2,
                    &ap_storage[1]);
        assert_packed_close_d(&ap_storage[1], &expected_storage[1], 6, 1.0e-12, "offset-subset");
        assert_complex_close_d(ap_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard ap[0]");
        assert_complex_close_d(ap_storage[7], expected_storage[7], 1.0e-12, "offset-subset guard ap[7]");
    }
}

int main(void) {
    srand(42);
    test_zspr2_upper_is_symmetric_not_hermitian();
    test_zspr2_lower_negative_strides();
    test_zspr2_row_major_flips_uplo();
    test_zspr2_zero_alpha_noop();
    test_zspr2_zero_dimension_noop();
    test_zspr2_offset_subset_windows();
    print_test_summary("zspr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
