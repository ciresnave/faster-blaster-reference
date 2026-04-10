#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex hermitian_matrix_entry(const double_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return zc(creal(a[row + (col * lda)]), 0.0);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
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

static void apply_hemv_expected_d(char uplo, int n, double_complex alpha, const double_complex *a, int lda,
                                  const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        double_complex sum = zc(0.0, 0.0);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += hermitian_matrix_entry(a, lda, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_zhemv_upper_ignores_imag_diagonal(void) {
    TEST_SUITE("ZHEMV basic");
    TEST_CASE("cblas_zhemv: upper Hermitian multiply ignores imaginary diagonal");
    {
        double_complex a[9] = {zc(3.0, 9.0),   zc(10.0, 10.0), zc(-4.0, -3.0), zc(1.0, 2.0), zc(4.0, -8.0),
                               zc(11.0, 11.0), zc(-2.0, 1.5),  zc(0.5, -0.25), zc(5.0, 7.0)};
        double_complex x[3] = {zc(1.0, -1.0), zc(2.0, 0.5), zc(-0.25, 3.0)};
        double_complex y[3] = {zc(1.0, 2.0), zc(-2.0, 1.0), zc(0.5, -1.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hemv_expected_d('U', 3, zc(1.5, -0.5), a, 3, x, 1, zc(-0.25, 0.75), expected, 1);

        cblas_zhemv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(1.5, -0.5), a, 3, x, 1, zc(-0.25, 0.75), y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "upper");
    }
}

static void test_zhemv_lower_negative_strides(void) {
    TEST_CASE("cblas_zhemv: lower Hermitian multiply supports negative strides");
    {
        double_complex a[9] = {zc(2.0, 4.0),   zc(1.0, -2.0),  zc(-1.5, 0.75), zc(12.0, 12.0), zc(3.0, 5.0),
                               zc(0.25, -1.0), zc(13.0, 13.0), zc(14.0, 14.0), zc(6.0, 8.0)};
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.5), zc(1.0, 2.0)};
        double_complex y[3] = {zc(1.0, -3.0), zc(2.0, 4.0), zc(-0.5, 1.5)};
        double_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_hemv_expected_d('L', 3, zc(-0.5, 1.25), a, 3, x, -1, zc(0.5, -0.25), expected, -1);

        cblas_zhemv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(-0.5, 1.25), a, 3, x, -1, zc(0.5, -0.25), y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_zhemv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zhemv: row-major matches flipped uplo");
    {
        double_complex x[3] = {zc(1.0, -0.5), zc(-2.0, 3.0), zc(0.75, 1.25)};
        double_complex y_col[3] = {zc(1.0, 1.0), zc(2.0, -1.0), zc(-3.0, 0.5)};
        double_complex y_row[3];
        double_complex a_lower[9] = {zc(2.0, 7.0),   zc(1.0, 0.5),   zc(-1.0, 2.0),  zc(15.0, 15.0), zc(4.0, -6.0),
                                     zc(3.0, -0.25), zc(16.0, 16.0), zc(17.0, 17.0), zc(5.0, 9.0)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_zhemv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(1.0, 0.25), a_lower, 3, x, 1, zc(0.0, 0.0), y_col, 1);
        cblas_zhemv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, zc(1.0, 0.25), a_lower, 3, x, 1, zc(0.0, 0.0), y_row, 1);
        assert_vector_close_d(y_row, y_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_zhemv_upper_ignores_imag_diagonal();
    test_zhemv_lower_negative_strides();
    test_zhemv_row_major_flips_uplo();
    print_test_summary("zhemv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
