#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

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

static void assert_stored_triangle_close_d(const double_complex *actual, const double_complex *expected, int n, int lda,
                                           int lower, double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s A[%d,%d]", prefix, row, col);
            assert_complex_close_d(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void apply_syr2_expected_d(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                  const double_complex *y, int incy, double_complex *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (col * lda)] += (alpha * x[x_start + (row * incx)] * y[y_start + (col * incy)]) +
                                    (alpha * y[y_start + (row * incy)] * x[x_start + (col * incx)]);
        }
    }
}

static void test_zsyr2_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("ZSYR2 basic");
    TEST_CASE("cblas_zsyr2: upper update is symmetric, not Hermitian");
    {
        double_complex a[9] = {zc(1.0, 0.5),   zc(50.0, 50.0), zc(51.0, 51.0), zc(2.0, -1.0), zc(3.0, 1.25),
                               zc(52.0, 52.0), zc(-4.0, 2.0),  zc(0.75, -0.5), zc(5.0, -2.0)};
        double_complex expected[9];
        double_complex hermitian_like[9];
        double_complex x[3] = {zc(1.0, 2.0), zc(-0.5, 3.0), zc(2.5, -1.0)};
        double_complex y[3] = {zc(-1.5, 0.5), zc(2.0, -0.25), zc(0.75, 1.5)};

        memcpy(expected, a, sizeof(a));
        memcpy(hermitian_like, a, sizeof(a));
        apply_syr2_expected_d('U', 3, zc(0.75, -0.5), x, 1, y, 1, expected, 3);

        hermitian_like[0 + (0 * 3)] += (zc(0.75, -0.5) * x[0] * conj(y[0])) + (zc(0.75, -0.5) * y[0] * conj(x[0]));
        hermitian_like[0 + (1 * 3)] += (zc(0.75, -0.5) * x[0] * conj(y[1])) + (zc(0.75, -0.5) * y[0] * conj(x[1]));
        hermitian_like[1 + (1 * 3)] += (zc(0.75, -0.5) * x[1] * conj(y[1])) + (zc(0.75, -0.5) * y[1] * conj(x[1]));
        hermitian_like[0 + (2 * 3)] += (zc(0.75, -0.5) * x[0] * conj(y[2])) + (zc(0.75, -0.5) * y[0] * conj(x[2]));
        hermitian_like[1 + (2 * 3)] += (zc(0.75, -0.5) * x[1] * conj(y[2])) + (zc(0.75, -0.5) * y[1] * conj(x[2]));
        hermitian_like[2 + (2 * 3)] += (zc(0.75, -0.5) * x[2] * conj(y[2])) + (zc(0.75, -0.5) * y[2] * conj(x[2]));

        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(0.75, -0.5), x, 1, y, 1, a, 3);

        assert_stored_triangle_close_d(a, expected, 3, 3, 0, 1.0e-12, "upper symmetric");
        ASSERT_TRUE(fabs(creal(expected[0 + (1 * 3)] - hermitian_like[0 + (1 * 3)])) > 1.0e-12 ||
                        fabs(cimag(expected[0 + (1 * 3)] - hermitian_like[0 + (1 * 3)])) > 1.0e-12,
                    "ZSYR2 must not conjugate mirrored factors");
    }
}

static void test_zsyr2_lower_negative_strides(void) {
    TEST_CASE("cblas_zsyr2: lower update supports negative strides");
    {
        double_complex a[9] = {zc(2.0, -1.0),  zc(1.0, 3.0),   zc(-2.0, 1.0),  zc(60.0, 60.0), zc(4.0, 0.5),
                               zc(0.25, -2.0), zc(61.0, 61.0), zc(62.0, 62.0), zc(6.0, 1.5)};
        double_complex expected[9];
        double_complex x[3] = {zc(3.0, -1.0), zc(-2.0, 0.25), zc(1.0, 2.0)};
        double_complex y[3] = {zc(-0.5, 1.5), zc(2.25, -1.0), zc(0.75, 0.5)};

        memcpy(expected, a, sizeof(a));
        apply_syr2_expected_d('L', 3, zc(-1.0, 0.5), x, -1, y, -1, expected, 3);

        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(-1.0, 0.5), x, -1, y, -1, a, 3);
        assert_stored_triangle_close_d(a, expected, 3, 3, 1, 1.0e-12, "lower neg stride");
    }
}

static void test_zsyr2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zsyr2: row-major matches flipped uplo");
    {
        double_complex a_col[9] = {zc(2.0, 1.0), zc(1.5, -0.25), zc(-1.0, 2.0),  zc(70.0, 70.0), zc(3.0, -1.5),
                                   zc(0.5, 1.0), zc(71.0, 71.0), zc(72.0, 72.0), zc(4.0, 0.75)};
        double_complex a_row[9];
        double_complex x[3] = {zc(0.5, 1.0), zc(-1.5, 2.0), zc(3.0, -0.5)};
        double_complex y[3] = {zc(-2.0, 0.75), zc(1.25, -1.5), zc(0.5, 2.5)};

        memcpy(a_row, a_col, sizeof(a_col));
        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, zc(1.25, -0.75), x, 1, y, 1, a_col, 3);
        cblas_zsyr2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, zc(1.25, -0.75), x, 1, y, 1, a_row, 3);
        assert_stored_triangle_close_d(a_row, a_col, 3, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_zsyr2_zero_alpha_noop(void) {
    TEST_CASE("cblas_zsyr2: zero alpha leaves matrix unchanged");
    {
        double_complex a[4] = {zc(1.0, 2.0), zc(80.0, 80.0), zc(-3.0, 0.5), zc(4.0, -1.0)};
        double_complex original[4];
        double_complex x[2] = {zc(2.0, 1.0), zc(-1.0, 3.0)};
        double_complex y[2] = {zc(-0.5, 2.0), zc(1.5, -1.0)};

        memcpy(original, a, sizeof(a));
        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, zc(0.0, 0.0), x, 1, y, 1, a, 2);
        assert_stored_triangle_close_d(a, original, 2, 2, 0, 1.0e-12, "zero alpha");
    }
}

static void test_zsyr2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_zsyr2: zero dimension quick return leaves matrix unchanged");
    {
        double_complex a[4] = {zc(NAN, -0.0), zc(80.0, 80.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(80.0, 80.0), zc(INFINITY, -INFINITY),
                                      zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[2] = {zc(-INFINITY, NAN), zc(NAN, INFINITY)};

        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, zc(0.75, -0.5), x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, original, 4, 0.0), "zero dimension");
    }
}

static void test_zsyr2_offset_subset_windows(void) {
    TEST_CASE("cblas_zsyr2: offset subset uses only embedded x/y windows and submatrix");
    {
        double_complex a_storage[25] = {zc(10.0, 0.0), zc(11.0, 0.0), zc(12.0, 0.0), zc(13.0, 0.0), zc(14.0, 0.0),
                                        zc(20.0, 0.0), zc(21.0, 1.0), zc(22.0, 1.0), zc(23.0, 1.0), zc(24.0, 1.0),
                                        zc(30.0, 0.0), zc(31.0, 2.0), zc(32.0, 2.0), zc(33.0, 2.0), zc(34.0, 2.0),
                                        zc(40.0, 0.0), zc(41.0, 3.0), zc(42.0, 3.0), zc(43.0, 3.0), zc(44.0, 3.0),
                                        zc(50.0, 0.0), zc(51.0, 4.0), zc(52.0, 4.0), zc(53.0, 4.0), zc(54.0, 4.0)};
        double_complex expected_storage[25];
        double_complex x_storage[7] = {zc(90.0, 0.0), zc(1.0, 2.0),  zc(80.0, 0.0), zc(-0.5, 3.0),
                                       zc(70.0, 0.0), zc(2.5, -1.0), zc(60.0, 0.0)};
        double_complex y_storage[7] = {zc(95.0, 0.0), zc(-1.5, 0.5), zc(85.0, 0.0), zc(2.0, -0.25),
                                       zc(75.0, 0.0), zc(0.75, 1.5), zc(65.0, 0.0)};

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_syr2_expected_d('U', 3, zc(0.75, -0.5), &x_storage[1], 2, &y_storage[1], 2, &expected_storage[6], 5);

        cblas_zsyr2(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, zc(0.75, -0.5), &x_storage[1], 2, &y_storage[1], 2, &a_storage[6],
                    5);
        assert_stored_triangle_close_d(&a_storage[6], &expected_storage[6], 3, 5, 0, 1.0e-12, "offset-subset");
        assert_complex_close_d(a_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard A[0,0]");
        assert_complex_close_d(a_storage[4], expected_storage[4], 1.0e-12, "offset-subset guard A[4,0]");
        assert_complex_close_d(a_storage[20], expected_storage[20], 1.0e-12, "offset-subset guard A[0,4]");
        assert_complex_close_d(a_storage[24], expected_storage[24], 1.0e-12, "offset-subset guard A[4,4]");
    }
}

int main(void) {
    srand(42);
    test_zsyr2_upper_is_symmetric_not_hermitian();
    test_zsyr2_lower_negative_strides();
    test_zsyr2_row_major_flips_uplo();
    test_zsyr2_zero_alpha_noop();
    test_zsyr2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_zsyr2_offset_subset_windows();
    print_test_summary("zsyr2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
