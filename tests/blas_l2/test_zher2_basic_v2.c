#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static void apply_her2_expected_d(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *a, int lda) {
    double_complex alpha_conj = conj(alpha);
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_i_index = x_start;
    int y_i_index = y_start;
    int upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        double_complex x_i = x[x_i_index];
        double_complex y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            double_complex update = (alpha * x_i * conj(y[y_j_index])) + (alpha_conj * y_i * conj(x[x_j_index]));

            if (i == j) {
                a[a_index] = zc(creal(a[a_index]) + creal(update), 0.0);
            } else {
                a[a_index] += update;
            }

            x_j_index += incx;
            y_j_index += incy;
        }

        x_i_index += incx;
        y_i_index += incy;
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

static void assert_real_diagonal_d(double_complex value, double tol, const char *label) {
    ASSERT_EQ_DBL(cimag(value), 0.0, tol, label);
}

static void assert_buffer_index_unchanged_d(const double_complex *actual, const double_complex *expected, int index,
                                            double tol, const char *label) {
    double real_diff = fabs(creal(actual[index]) - creal(expected[index]));
    double imag_diff = fabs(cimag(actual[index]) - cimag(expected[index]));

    if (real_diff > tol || imag_diff > tol) {
        char message[128];
        snprintf(message, sizeof(message), "%s index %d changed during subset update", label, index);
        fail_message(message);
        return;
    }

    ASSERT_TRUE(1, label);
}

static void test_zher2_subset_offset_upper(void) {
    TEST_SUITE("ZHER2 basic v2");
    TEST_CASE("cblas_zher2: subset offset upper update preserves surrounding border");
    {
        const double tol = 1.0e-12;
        const int lda = 5;
        const int offset = 1 + lda;
        double_complex alpha = zc(0.5, -1.25);
        double_complex x[2] = {zc(1.0, -2.0), zc(0.5, 1.5)};
        double_complex y[2] = {zc(-1.5, 0.25), zc(2.0, -0.75)};
        double_complex a[20];
        double_complex expected[20];

        for (int i = 0; i < 20; ++i) {
            a[i] = zc((double)(i + 1), (double)(40 - i));
        }

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('U', 2, alpha, x, 1, y, 1, &expected[offset], lda);
        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, &a[offset], lda);

        assert_complex_close_d(a[offset], expected[offset], tol, "subset diag00");
        assert_complex_close_d(a[offset + lda], expected[offset + lda], tol, "subset off01");
        ASSERT_EQ_DBL(creal(a[offset + 1 + lda]), creal(expected[offset + 1 + lda]), tol, "subset diag11 real");
        ASSERT_EQ_DBL(cimag(a[offset + 1 + lda]), 0.0, tol, "subset diag11 imag zero");
        assert_buffer_index_unchanged_d(a, expected, offset - 1, tol, "subset prefix border");
        assert_buffer_index_unchanged_d(a, expected, 3 + (3 * lda), tol, "subset suffix border");
    }
}

static void test_zher2_subset_lower_nonunit_stride(void) {
    TEST_CASE("cblas_zher2: subset lower update accepts non-unit stride inputs");
    {
        const double tol = 1.0e-12;
        const int lda = 6;
        const int offset = 2 + lda;
        double_complex alpha = zc(-0.75, 0.5);
        double_complex x_storage[5] = {zc(1.0, 2.0), zc(90.0, -90.0), zc(-0.5, 1.25), zc(91.0, -91.0), zc(2.0, -1.0)};
        double_complex y_storage[5] = {zc(0.25, -1.0), zc(77.0, 70.0), zc(1.5, 0.5), zc(78.0, 71.0), zc(-2.0, 1.75)};
        double_complex a[30];
        double_complex expected[30];

        for (int i = 0; i < 30; ++i) {
            a[i] = zc((double)(10 + i), (double)(90 - i));
        }

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('l', 3, alpha, x_storage, 2, y_storage, 2, &expected[offset], lda);
        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x_storage, 2, y_storage, 2, &a[offset], lda);

        assert_complex_close_d(a[offset], expected[offset], tol, "lower subset diag00");
        assert_complex_close_d(a[offset + 1], expected[offset + 1], tol, "lower subset row1col0");
        assert_real_diagonal_d(a[offset + 2 + (2 * lda)], tol, "lower subset diag22 imag zero");
        assert_buffer_index_unchanged_d(a, expected, offset - 1, tol, "lower subset left border");
        assert_buffer_index_unchanged_d(a, expected, 5 + (3 * lda), tol, "lower subset bottom border");
    }
}

static void test_zher2_zero_stride_subset_noop(void) {
    TEST_CASE("cblas_zher2: subset quick return on zero stride leaves data untouched");
    {
        const int lda = 4;
        const int offset = 1 + lda;
        double_complex alpha = zc(2.0, -1.0);
        double_complex x[1] = {zc(3.0, -4.0)};
        double_complex y[2] = {zc(-2.0, 0.25), zc(1.0, 1.0)};
        double_complex a[16];
        double_complex expected[16];

        for (int i = 0; i < 16; ++i) {
            a[i] = zc((double)(20 + i), (double)(10 - i));
        }

        memcpy(expected, a, sizeof(a));
        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 0, y, 1, &a[offset], lda);

        assert_buffer_index_unchanged_d(a, expected, offset, 0.0, "zero stride subset diag");
        assert_buffer_index_unchanged_d(a, expected, offset + lda, 0.0, "zero stride subset offdiag");
    }
}

static void test_zher2_zero_alpha_subset_noop(void) {
    TEST_CASE("cblas_zher2: subset update with zero alpha is a no-op");
    {
        const int lda = 5;
        const int offset = 1 + (2 * lda);
        double_complex alpha = zc(0.0, 0.0);
        double_complex x[2] = {zc(-1.0, 0.5), zc(2.5, -3.0)};
        double_complex y[2] = {zc(0.25, 1.25), zc(-1.5, 2.0)};
        double_complex a[25];
        double_complex expected[25];

        for (int i = 0; i < 25; ++i) {
            a[i] = zc((double)(50 + i), (double)(70 - i));
        }

        memcpy(expected, a, sizeof(a));
        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 2, alpha, x, 1, y, 1, &a[offset], lda);

        assert_buffer_index_unchanged_d(a, expected, offset, 0.0, "zero alpha subset diag");
        assert_buffer_index_unchanged_d(a, expected, offset + 1, 0.0, "zero alpha subset lower entry");
    }
}

int main(void) {
    srand(42);
    test_zher2_subset_offset_upper();
    test_zher2_subset_lower_nonunit_stride();
    test_zher2_zero_stride_subset_noop();
    test_zher2_zero_alpha_subset_noop();
    print_test_summary("zher2 basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}