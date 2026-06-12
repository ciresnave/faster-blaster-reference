#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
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

static void assert_matrix_close_d(const double_complex *actual, const double_complex *expected, int n, int lda,
                                  double tol, const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_d(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void test_zher2_upper_general_case(void) {
    TEST_SUITE("ZHER2 basic");
    TEST_CASE("cblas_zher2: upper triangle general update");
    {
        double_complex alpha = zc(1.0, 2.0);
        double_complex x[2] = {zc(1.0, -1.0), zc(2.0, 0.5)};
        double_complex y[2] = {zc(-0.5, 1.0), zc(3.0, -2.0)};
        double_complex a[4] = {zc(2.0, 5.0), zc(8.0, 3.0), zc(1.0, -4.0), zc(6.0, -7.0)};
        double_complex expected[4];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('U', 2, alpha, x, 1, y, 1, expected, 2);

        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, a, 2);

        assert_matrix_close_d(a, expected, 2, 2, 1.0e-12, "upper");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-14, "A(0,0) imag cleared");
        ASSERT_EQ_DBL(cimag(a[3]), 0.0, 1.0e-14, "A(1,1) imag cleared");
    }
}

static void test_zher2_lower_negative_strides(void) {
    TEST_CASE("cblas_zher2: lower triangle supports negative strides");
    {
        double_complex alpha = zc(-0.75, 0.5);
        double_complex x[3] = {zc(2.0, -1.0), zc(-1.0, 0.25), zc(0.5, 1.5)};
        double_complex y[3] = {zc(1.5, 0.5), zc(-2.0, -1.0), zc(3.0, 0.25)};
        double_complex a[9] = {zc(1.0, 3.0), zc(7.0, 1.0),  zc(8.0, -2.0), zc(2.0, -1.0), zc(4.0, 5.0),
                               zc(9.0, 0.5), zc(-3.0, 2.0), zc(6.0, -4.0), zc(5.0, -6.0)};
        double_complex expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('L', 3, alpha, x, -1, y, -1, expected, 3);

        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, a, 3);

        assert_matrix_close_d(a, expected, 3, 3, 1.0e-12, "lower neg stride");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-14, "A(0,0) imag cleared lower");
        ASSERT_EQ_DBL(cimag(a[4]), 0.0, 1.0e-14, "A(1,1) imag cleared lower");
        ASSERT_EQ_DBL(cimag(a[8]), 0.0, 1.0e-14, "A(2,2) imag cleared lower");
    }
}

static void test_zher2_zero_alpha_noop(void) {
    TEST_CASE("cblas_zher2: zero alpha is a no-op");
    {
        double_complex alpha = zc(0.0, 0.0);
        double_complex x[2] = {zc(1.0, 2.0), zc(3.0, 4.0)};
        double_complex y[2] = {zc(-1.0, 1.0), zc(2.0, -2.0)};
        double_complex a[4] = {zc(1.0, 2.0), zc(3.0, 4.0), zc(5.0, 6.0), zc(7.0, 8.0)};
        double_complex expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, a, 2);
        assert_matrix_close_d(a, expected, 2, 2, 0.0, "zero alpha");
    }
}

static void test_zher2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_zher2: row-major update matches flipped uplo");
    {
        double_complex alpha = zc(1.25, -0.75);
        double_complex x[3] = {zc(1.0, -2.0), zc(0.5, 1.5), zc(-3.0, 0.25)};
        double_complex y[3] = {zc(-0.5, 1.0), zc(2.0, -1.5), zc(0.75, 2.5)};
        double_complex a_col[9] = {zc(1.0, 4.0),  zc(-2.0, 1.0), zc(5.0, -3.0), zc(0.5, -2.5), zc(3.0, 6.0),
                                   zc(-1.0, 5.0), zc(4.0, -1.5), zc(2.5, 0.25), zc(-2.0, 7.0)};
        double_complex a_row[9];

        memcpy(a_row, a_col, sizeof(a_col));

        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, 1, y, 1, a_col, 3);
        cblas_zher2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, alpha, x, 1, y, 1, a_row, 3);

        assert_matrix_close_d(a_row, a_col, 3, 3, 1.0e-12, "row-major");
        ASSERT_EQ_DBL(cimag(a_row[0]), 0.0, 1.0e-14, "row-major A(0,0) imag cleared");
        ASSERT_EQ_DBL(cimag(a_row[4]), 0.0, 1.0e-14, "row-major A(1,1) imag cleared");
        ASSERT_EQ_DBL(cimag(a_row[8]), 0.0, 1.0e-14, "row-major A(2,2) imag cleared");
    }
}

static void test_zher2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_zher2: zero-dimension quick return leaves matrix unchanged");
    {
        double_complex alpha = zc(1.25, -0.75);
        double_complex x[2] = {zc(NAN, -INFINITY), zc(INFINITY, NAN)};
        double_complex y[2] = {zc(-INFINITY, NAN), zc(NAN, INFINITY)};
        double_complex a[4] = {zc(NAN, -0.0), zc(3.0, 4.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(3.0, 4.0), zc(INFINITY, -INFINITY),
                                      zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};

        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(a, expected, 4, 0.0), "zero dimension");
    }
}

static void test_zher2_offset_submatrix_window_matches_expected(void) {
    TEST_CASE("cblas_zher2: offset x/y windows and embedded submatrix match expected result");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        double_complex alpha = zc(1.25, -0.75);
        double_complex x_storage[5] = {zc(-9.0, 1.0), zc(2.0, -1.0), zc(8.0, -3.0), zc(-1.5, 0.5), zc(7.0, 4.0)};
        double_complex y_storage[5] = {zc(-8.0, 2.0), zc(1.0, -3.0), zc(6.0, -4.0), zc(0.5, 2.5), zc(5.0, 3.0)};
        double_complex a_storage[10] = {zc(50.0, 0.0), zc(3.0, -7.0), zc(41.0, 1.0), zc(42.0, 2.0), zc(43.0, 3.0),
                                        zc(2.0, 1.5),  zc(-1.0, 8.0), zc(44.0, 4.0), zc(45.0, 5.0), zc(51.0, 0.0)};
        double_complex expected_storage[10];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_her2_expected_d('U', n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_zher2(CBLAS_COL_MAJOR, CBLAS_UPPER, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1],
                    lda);

        assert_matrix_close_d(&a_storage[1], &expected_storage[1], n, lda, 1.0e-12, "offset window");
        ASSERT_EQ_DBL(cimag(a_storage[1]), 0.0, 1.0e-14, "offset A(0,0) imag cleared");
        ASSERT_EQ_DBL(cimag(a_storage[6]), 0.0, 1.0e-14, "offset A(1,1) imag cleared");
        assert_complex_close_d(a_storage[0], zc(50.0, 0.0), 1.0e-12, "a guard before");
        assert_complex_close_d(a_storage[2], zc(41.0, 1.0), 1.0e-12, "a pad 1");
        assert_complex_close_d(a_storage[3], zc(42.0, 2.0), 1.0e-12, "a pad 2");
        assert_complex_close_d(a_storage[4], zc(43.0, 3.0), 1.0e-12, "a pad 3");
        assert_complex_close_d(a_storage[7], zc(44.0, 4.0), 1.0e-12, "a pad 4");
        assert_complex_close_d(a_storage[8], zc(45.0, 5.0), 1.0e-12, "a pad 5");
        assert_complex_close_d(a_storage[9], zc(51.0, 0.0), 1.0e-12, "a guard after");
        assert_complex_close_d(x_storage[0], zc(-9.0, 1.0), 1.0e-12, "x guard before");
        assert_complex_close_d(x_storage[4], zc(7.0, 4.0), 1.0e-12, "x guard after");
        assert_complex_close_d(y_storage[0], zc(-8.0, 2.0), 1.0e-12, "y guard before");
        assert_complex_close_d(y_storage[4], zc(5.0, 3.0), 1.0e-12, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_zher2_upper_general_case();
    test_zher2_lower_negative_strides();
    test_zher2_zero_alpha_noop();
    test_zher2_row_major_flips_uplo();
    test_zher2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_zher2_offset_submatrix_window_matches_expected();
    print_test_summary("zher2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
