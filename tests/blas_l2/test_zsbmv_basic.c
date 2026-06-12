#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex symmetric_banded_entry(const double_complex *a, int lda, int k, int upper, int row, int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return zc(0.0, 0.0);
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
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

static void apply_sbmv_expected_d(char uplo, int n, int k, double_complex alpha, const double_complex *a, int lda,
                                  const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        int y_index = y_start + (row * incy);
        int col_start = (row > k) ? (row - k) : 0;
        int col_end = ((row + k) < (n - 1)) ? (row + k) : (n - 1);
        double_complex sum = zc(0.0, 0.0);

        for (int col = col_start; col <= col_end; ++col) {
            sum += symmetric_banded_entry(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_zsbmv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("ZSBMV basic");
    TEST_CASE("cblas_zsbmv: upper symmetric banded multiply is not Hermitian");
    {
        double_complex a[6] = {zc(0.0, 0.0), zc(3.0, 1.0), zc(1.0, 2.0), zc(4.0, -3.0), zc(-2.0, 1.5), zc(5.0, 2.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex y[3] = {zc(1.0, 2.0), zc(-2.0, 1.0), zc(0.5, -1.5)};
        double_complex expected[3];
        double_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_sbmv_expected_d('U', 3, 1, zc(1.5, -0.5), a, 2, x, 1, zc(-0.25, 0.75), expected, 1);

        hermitian_like[0] = (zc(-0.25, 0.75) * hermitian_like[0]) + (zc(1.5, -0.5) * ((a[1] * x[0]) + (a[2] * x[1])));
        hermitian_like[1] = (zc(-0.25, 0.75) * hermitian_like[1]) +
                            (zc(1.5, -0.5) * ((conj(a[2]) * x[0]) + (a[3] * x[1]) + (a[4] * x[2])));
        hermitian_like[2] =
            (zc(-0.25, 0.75) * hermitian_like[2]) + (zc(1.5, -0.5) * ((conj(a[4]) * x[1]) + (a[5] * x[2])));

        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, zc(1.5, -0.5), a, 2, x, 1, zc(-0.25, 0.75), y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper");
        ASSERT_TRUE(fabs(creal(expected[1] - hermitian_like[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1] - hermitian_like[1])) > 1.0e-12,
                    "ZSBMV must not conjugate mirrored band entries or zero the diagonal imaginary part");
    }
}

static void test_zsbmv_lower_negative_strides(void) {
    TEST_CASE("cblas_zsbmv: lower symmetric banded multiply supports negative strides");
    {
        double_complex a[6] = {zc(2.0, 4.0), zc(1.0, -2.0), zc(3.0, 5.0), zc(-1.5, 0.75), zc(6.0, 8.0), zc(0.0, 0.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex y[3] = {zc(1.0, -3.0), zc(2.0, 4.0), zc(-0.5, 1.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_d('L', 3, 1, zc(-0.5, 1.25), a, 2, x, -1, zc(0.5, -0.25), expected, -1);

        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, zc(-0.5, 1.25), a, 2, x, -1, zc(0.5, -0.25), y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_zsbmv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zsbmv: row-major matches flipped uplo");
    {
        double_complex x[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex y_col[3] = {zc(1.0, 1.0), zc(2.0, -1.0), zc(-3.0, 0.5)};
        double_complex y_row[3];
        double_complex a_lower[6] = {zc(2.0, 7.0),  zc(1.0, 0.5), zc(4.0, -6.0),
                                     zc(-1.0, 2.0), zc(5.0, 9.0), zc(0.0, 0.0)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, zc(1.0, 0.25), a_lower, 2, x, 1, zc(0.0, 0.0), y_col, 1);
        cblas_zsbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, zc(1.0, 0.25), a_lower, 2, x, 1, zc(0.0, 0.0), y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_zsbmv_zero_alpha_leaves_beta_scaled_y(void) {
    TEST_CASE("cblas_zsbmv: zero alpha leaves only beta-scaled y");
    {
        double_complex a[4] = {zc(0.0, 0.0), zc(1.0, 2.0), zc(-3.0, 0.5), zc(4.0, -1.0)};
        double_complex x[2] = {zc(2.0, 1.0), zc(-1.0, 3.0)};
        double_complex y[2] = {zc(-0.5, 2.0), zc(1.5, -1.0)};
        double_complex expected[2];

        memcpy(expected, y, sizeof(y));
        expected[0] *= zc(0.25, -0.5);
        expected[1] *= zc(0.25, -0.5);

        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 1, zc(0.0, 0.0), a, 2, x, 1, zc(0.25, -0.5), y, 1);
        assert_vector_close_d(y, expected, 2, 1, 1.0e-12, "zero alpha");
    }
}

static void test_zsbmv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_zsbmv: zero dimension quick return leaves y unchanged");
    {
        double_complex alpha = zc(1.25, -0.5);
        double_complex beta = zc(-0.25, 0.75);
        double_complex a[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[3] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 1, alpha, a, 2, x, 1, beta, y, 1);
        ASSERT_TRUE(compare_complex_double_array_ieee(y, original, 3, 0.0), "zero-dimension y");
    }
}

static void test_zsbmv_offset_windows_match_expected(void) {
    TEST_CASE("cblas_zsbmv: offset x/y and embedded band window match expected result");
    {
        int n = 2;
        int k = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        double_complex alpha = zc(-1.25, 0.5);
        double_complex beta = zc(0.25, -0.25);
        double_complex a_storage[8] = {zc(50.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0),  zc(4.0, 1.0),
                                       zc(51.0, 0.0), zc(1.0, 2.0), zc(3.0, -1.5), zc(52.0, 0.0)};
        double_complex x_storage[5] = {zc(-9.0, 1.0), zc(2.0, -1.0), zc(8.0, -3.0), zc(-1.5, 0.5), zc(7.0, 4.0)};
        double_complex y_storage[5] = {zc(-7.0, 2.0), zc(1.0, -3.0), zc(5.0, -4.0), zc(-2.0, 4.0), zc(4.0, 3.0)};
        double_complex expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_sbmv_expected_d('U', n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1],
                              incy);

        cblas_zsbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                    &y_storage[1], incy);

        assert_vector_close_d(&y_storage[1], &expected_storage[1], n, incy, 1.0e-12, "offset window");
        assert_complex_close_d(a_storage[0], zc(50.0, 0.0), 1.0e-12, "a guard before");
        assert_complex_close_d(a_storage[7], zc(52.0, 0.0), 1.0e-12, "a guard after");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "x guard before");
        assert_complex_close_d(x_storage[4], zc(7.0, 4.0), 1.0e-12, "x guard after");
        assert_complex_close_d(y_storage[0], zc(-7.0, 2.0), 1.0e-12, "y guard before");
        assert_complex_close_d(y_storage[4], zc(4.0, 3.0), 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_zsbmv_upper_is_symmetric_not_hermitian();
    test_zsbmv_lower_negative_strides();
    test_zsbmv_row_major_flips_uplo();
    test_zsbmv_zero_alpha_leaves_beta_scaled_y();
    test_zsbmv_zero_dimension_quick_return_leaves_y_unchanged();
    test_zsbmv_offset_windows_match_expected();
    print_test_summary("zsbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
