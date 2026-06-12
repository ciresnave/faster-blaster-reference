#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static int packed_index(int upper, int n, int row, int col) {
    if (upper) {
        return (col * (col + 1)) / 2 + row;
    }
    return col * n - (col * (col - 1)) / 2 + (row - col);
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

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_packed_prefix_close_d(const double_complex *actual, const double_complex *expected, int count,
                                         double tol, const char *prefix) {
    for (int i = 0; i < count; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s ap[%d]", prefix, i);
        assert_complex_close_d(actual[i], expected[i], tol, label);
    }
}

static void assert_real_diagonal_d(double_complex value, double tol, const char *label) {
    ASSERT_EQ_DBL(cimag(value), 0.0, tol, label);
}

static void assert_buffer_index_unchanged_d(const double_complex *actual, const double_complex *expected, int index,
                                            double tol, const char *label) {
    double real_diff = fabs(creal(actual[index]) - creal(expected[index]));
    double imag_diff = fabs(cimag(actual[index]) - cimag(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset prefix update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_zhpr2_subset_prefix_upper(void) {
    TEST_SUITE("ZHPR2 basic v2");
    TEST_CASE("cblas_zhpr2: subset packed prefix upper update preserves trailing tail");
    {
        const double tol = 1.0e-12;
        double_complex alpha = zc(0.5, -1.25);
        double_complex x[2] = {zc(1.0, -2.0), zc(0.5, 1.5)};
        double_complex y[2] = {zc(-1.5, 0.25), zc(2.0, -0.75)};
        double_complex ap[6] = {zc(1.0, 10.0), zc(2.0, 9.0), zc(3.0, 8.0), zc(40.0, 4.0), zc(41.0, 3.0), zc(42.0, 2.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_d('U', 2, alpha, x, 1, y, 1, expected);
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_packed_prefix_close_d(ap, expected, 3, tol, "subset upper prefix");
        assert_real_diagonal_d(ap[0], tol, "subset upper diag0 imag zero");
        assert_real_diagonal_d(ap[2], tol, "subset upper diag1 imag zero");
        assert_buffer_index_unchanged_d(ap, expected, 3, tol, "subset upper tail 0");
        assert_buffer_index_unchanged_d(ap, expected, 5, tol, "subset upper tail 2");
    }
}

static void test_zhpr2_subset_prefix_lower_negative_stride(void) {
    TEST_CASE("cblas_zhpr2: subset packed prefix lower update accepts negative strides and preserves tail");
    {
        const double tol = 1.0e-12;
        double_complex alpha = zc(-0.75, 0.5);
        double_complex x[3] = {zc(2.0, -1.0), zc(-1.0, 0.25), zc(0.5, 1.5)};
        double_complex y[3] = {zc(1.5, 0.5), zc(-2.0, -1.0), zc(3.0, 0.25)};
        double_complex ap[9] = {zc(3.0, 12.0), zc(4.0, 11.0), zc(5.0, 10.0), zc(6.0, 9.0), zc(7.0, 8.0),
                                zc(8.0, 7.0),  zc(90.0, 6.0), zc(91.0, 5.0), zc(92.0, 4.0)};
        double_complex expected[9];

        memcpy(expected, ap, sizeof(ap));
        apply_hpr2_expected_d('L', 3, alpha, x, -1, y, -1, expected);
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, ap);

        assert_packed_prefix_close_d(ap, expected, 6, tol, "subset lower prefix");
        assert_real_diagonal_d(ap[packed_index(0, 3, 0, 0)], tol, "subset lower diag0 imag zero");
        assert_real_diagonal_d(ap[packed_index(0, 3, 2, 2)], tol, "subset lower diag2 imag zero");
        assert_buffer_index_unchanged_d(ap, expected, 6, tol, "subset lower tail 0");
        assert_buffer_index_unchanged_d(ap, expected, 8, tol, "subset lower tail 2");
    }
}

static void test_zhpr2_zero_n_subset_prefix_noop(void) {
    TEST_CASE("cblas_zhpr2: subset packed prefix quick return on zero n leaves buffer untouched");
    {
        double_complex alpha = zc(2.0, -1.0);
        double_complex x[1] = {zc(3.0, -4.0)};
        double_complex y[1] = {zc(-2.0, 0.25)};
        double_complex ap[6] = {zc(5.0, 1.0), zc(6.0, 2.0), zc(7.0, 3.0), zc(50.0, 4.0), zc(51.0, 5.0), zc(52.0, 6.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, ap);

        assert_buffer_index_unchanged_d(ap, expected, 0, 0.0, "zero n prefix");
        assert_buffer_index_unchanged_d(ap, expected, 5, 0.0, "zero n tail");
    }
}

static void test_zhpr2_zero_stride_subset_prefix_noop(void) {
    TEST_CASE("cblas_zhpr2: subset packed prefix quick return on zero stride leaves buffer untouched");
    {
        double_complex alpha = zc(1.5, 0.25);
        double_complex x[1] = {zc(-2.0, 1.0)};
        double_complex y[2] = {zc(0.5, -1.0), zc(2.0, 0.5)};
        double_complex ap[6] = {zc(9.0, 1.0), zc(10.0, 2.0), zc(11.0, 3.0), zc(60.0, 4.0), zc(61.0, 5.0), zc(62.0, 6.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 2, alpha, x, 0, y, 1, ap);

        assert_buffer_index_unchanged_d(ap, expected, 0, 0.0, "zero stride prefix");
        assert_buffer_index_unchanged_d(ap, expected, 4, 0.0, "zero stride tail");
    }
}

static void test_zhpr2_zero_alpha_subset_prefix_noop(void) {
    TEST_CASE("cblas_zhpr2: subset packed prefix update with zero alpha is a no-op");
    {
        double_complex alpha = zc(0.0, 0.0);
        double_complex x[2] = {zc(1.0, 2.0), zc(-0.5, 1.5)};
        double_complex y[2] = {zc(-1.5, 0.25), zc(2.0, -0.75)};
        double_complex ap[6] = {zc(13.0, 1.0), zc(14.0, 2.0), zc(15.0, 3.0), zc(70.0, 4.0), zc(71.0, 5.0), zc(72.0, 6.0)};
        double_complex expected[6];

        memcpy(expected, ap, sizeof(ap));
        cblas_zhpr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, ap);

        assert_buffer_index_unchanged_d(ap, expected, 1, 0.0, "zero alpha prefix");
        assert_buffer_index_unchanged_d(ap, expected, 5, 0.0, "zero alpha tail");
    }
}

int main(void) {
    srand(42);
    test_zhpr2_subset_prefix_upper();
    test_zhpr2_subset_prefix_lower_negative_stride();
    test_zhpr2_zero_n_subset_prefix_noop();
    test_zhpr2_zero_stride_subset_prefix_noop();
    test_zhpr2_zero_alpha_subset_prefix_noop();
    print_test_summary("zhpr2 basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
