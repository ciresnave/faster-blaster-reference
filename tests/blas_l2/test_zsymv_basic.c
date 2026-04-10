#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex symmetric_matrix_entry(const double_complex *a, int lda, int lower, int row, int col) {
    if (lower) {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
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

static void apply_symv_expected_d(char uplo, int n, double_complex alpha, const double_complex *a, int lda,
                                  const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double_complex sum = zc(0.0, 0.0);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_matrix_entry(a, lda, lower, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_zsymv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("ZSYMV basic");
    TEST_CASE("cblas_zsymv: upper path uses symmetric, not Hermitian, off-diagonals");
    {
        double_complex a[9] = {zc(2.0, 1.0),   zc(10.0, 10.0), zc(11.0, 11.0), zc(1.0, 2.0), zc(3.0, -1.0),
                               zc(12.0, 12.0), zc(-2.0, 1.5),  zc(0.5, -0.25), zc(4.0, 2.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex y[3] = {zc(1.0, 2.0), zc(-2.0, 1.0), zc(0.5, -1.5)};
        double_complex expected[3];
        double_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_symv_expected_d('U', 3, zc(1.5, -0.5), a, 3, x, 1, zc(-0.25, 0.75), expected, 1);

        for (int row = 0; row < 3; ++row) {
            double_complex sum = zc(0.0, 0.0);
            for (int col = 0; col < 3; ++col) {
                double_complex entry;
                if (row <= col) {
                    entry = a[row + (col * 3)];
                } else {
                    entry = conj(a[col + (row * 3)]);
                }
                sum += entry * x[col];
            }
            hermitian_like[row] = (zc(1.5, -0.5) * sum) + (zc(-0.25, 0.75) * hermitian_like[row]);
        }

        cblas_zsymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(1.5, -0.5), a, 3, x, 1, zc(-0.25, 0.75), y, 1);

        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper symmetric");
        ASSERT_TRUE(fabs(creal(expected[1]) - creal(hermitian_like[1])) > 1.0e-12 ||
                        fabs(cimag(expected[1]) - cimag(hermitian_like[1])) > 1.0e-12,
                    "ZSYMV must not conjugate mirrored off-diagonals");
    }
}

static void test_zsymv_lower_negative_strides(void) {
    TEST_CASE("cblas_zsymv: lower path supports negative strides");
    {
        double_complex a[9] = {zc(2.0, 1.0),   zc(1.0, -2.0),  zc(-1.5, 0.75), zc(13.0, 13.0), zc(3.0, -1.0),
                               zc(0.25, -1.0), zc(14.0, 14.0), zc(15.0, 15.0), zc(4.0, 2.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex y[3] = {zc(1.0, -3.0), zc(2.0, 4.0), zc(-0.5, 1.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_d('L', 3, zc(-0.5, 1.25), a, 3, x, -1, zc(0.5, -0.25), expected, -1);

        cblas_zsymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(-0.5, 1.25), a, 3, x, -1, zc(0.5, -0.25), y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_zsymv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zsymv: row-major matches flipped uplo");
    {
        double_complex x[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex y_col[3] = {zc(1.0, 1.0), zc(2.0, -1.0), zc(-3.0, 0.5)};
        double_complex y_row[3];
        double_complex a_lower[9] = {zc(2.0, 7.0),   zc(1.0, 0.5),   zc(-1.0, 2.0),  zc(16.0, 16.0), zc(4.0, -6.0),
                                     zc(3.0, -0.25), zc(17.0, 17.0), zc(18.0, 18.0), zc(5.0, 9.0)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_zsymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(1.0, 0.25), a_lower, 3, x, 1, zc(0.0, 0.0), y_col, 1);
        cblas_zsymv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, zc(1.0, 0.25), a_lower, 3, x, 1, zc(0.0, 0.0), y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_zsymv_upper_is_symmetric_not_hermitian();
    test_zsymv_lower_negative_strides();
    test_zsymv_row_major_flips_uplo();
    print_test_summary("zsymv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
