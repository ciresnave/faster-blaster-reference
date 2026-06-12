
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static void assert_vector_close_d(const double *actual, const double *expected, int n, int inc, double tol,
                                  const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        ASSERT_EQ_DBL(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void apply_gemv_expected_d(char trans, int m, int n, double alpha, const double *a, int lda, const double *x,
                                  int incx, double beta, double *y, int incy) {
    int transpose = (trans == 'T' || trans == 't');
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (alpha == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double sum = 0.0;
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                sum += a[row + (col * lda)] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void apply_row_major_gemv_expected_d(char trans, int m, int n, double alpha, const double *a, int lda,
                                            const double *x, int incx, double beta, double *y, int incy) {
    int transpose = (trans == 'T' || trans == 't');
    int len_x = transpose ? m : n;
    int len_y = transpose ? n : m;
    int x_start = (incx > 0) ? 0 : (1 - len_x) * incx;
    int y_start = (incy > 0) ? 0 : (1 - len_y) * incy;
    int y_index = y_start;

    for (int i = 0; i < len_y; ++i) {
        y[y_index] *= beta;
        y_index += incy;
    }

    if (alpha == 0.0) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;
            int x_index = x_start;

            for (int col = 0; col < n; ++col) {
                sum += a[(row * lda) + col] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            double sum = 0.0;
            int x_index = x_start;

            for (int row = 0; row < m; ++row) {
                sum += a[(row * lda) + col] * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_dgemv_no_transpose_with_beta(void) {
    TEST_SUITE("DGEMV basic");
    TEST_CASE("cblas_dgemv: no-transpose with beta");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        double alpha = 1.25;
        double beta = -0.5;
        double a[6] = {1.0, 4.0, -2.0, 0.0, 5.0, -1.0};
        double x[3] = {1.0, 0.5, -3.0};
        double y[2] = {2.0, -1.5};
        double expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('N', m, n, alpha, a, lda, x, 1, beta, expected, 1);

        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, 1, beta, y, 1);
        assert_vector_close_d(y, expected, 2, 1, 1.0e-12, "no-transpose");
    }
}

static void test_dgemv_transpose_negative_strides(void) {
    TEST_CASE("cblas_dgemv: transpose with negative strides");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        double alpha = -0.75;
        double beta = 0.5;
        double a[6] = {2.0, 1.0, -4.0, 2.5, 0.25, -3.0};
        double x[2] = {1.0, -2.0};
        double y[3] = {0.5, -1.0, 2.0};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('T', m, n, alpha, a, lda, x, -1, beta, expected, -1);

        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, alpha, a, lda, x, -1, beta, y, -1);
        assert_vector_close_d(y, expected, 3, -1, 1.0e-12, "transpose-neg-stride");
    }
}

static void test_dgemv_zero_alpha_scales_y_only(void) {
    TEST_CASE("cblas_dgemv: zero alpha only scales y by beta");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double x[2] = {5.0, -2.0};
        double y[2] = {1.5, -3.0};
        double expected[2];

        memcpy(expected, y, sizeof(y));
        apply_gemv_expected_d('N', m, n, 0.0, a, lda, x, 1, -1.0, expected, 1);

        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, 0.0, a, lda, x, 1, -1.0, y, 1);
        assert_vector_close_d(y, expected, 2, 1, 0.0, "zero-alpha");
    }
}

static void test_dgemv_row_major_no_transpose(void) {
    TEST_CASE("cblas_dgemv: row-major no-transpose");
    {
        int m = 3;
        int n = 2;
        int lda = 2;
        double alpha = 0.25;
        double beta = 1.0;
        double a[6] = {1.0, -2.0, 0.5, 3.0, -1.5, 2.0};
        double x[2] = {-1.5, 0.25};
        double y[3] = {0.0, 2.0, -3.0};
        double expected[3];

        memcpy(expected, y, sizeof(y));
        apply_row_major_gemv_expected_d('N', m, n, alpha, a, lda, x, 1, beta, expected, 1);

        cblas_dgemv(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, x, 1, beta, y, 1);
        assert_vector_close_d(y, expected, 3, 1, 1.0e-12, "row-major");
    }
}

static void test_dgemv_zero_dimension_quick_return_leaves_y_unchanged(void) {
    TEST_CASE("cblas_dgemv: zero dimension quick return leaves y unchanged");
    {
        double a[2] = {INFINITY, NAN};
        double x[2] = {NAN, INFINITY};
        double y[3] = {NAN, -0.0, INFINITY};
        double expected[3] = {NAN, -0.0, INFINITY};

        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, 0, 2, 1.25, a, 1, x, 1, -0.5, y, 1);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 3, 0.0), "zero-dimension y unchanged");
    }
}

static void test_dgemv_offset_subset_windows(void) {
    TEST_CASE("cblas_dgemv: offset subset uses only embedded x and y windows");
    {
        int m = 2;
        int n = 3;
        int lda = 2;
        int incx = 2;
        int incy = 2;
        double alpha = 1.25;
        double beta = -0.5;
        double a[6] = {1.0, 4.0, -2.0, 0.0, 5.0, -1.0};
        double x_storage[7] = {90.0, 1.0, 80.0, 0.5, 70.0, -3.0, 60.0};
        double y_storage[5] = {50.0, 2.0, 40.0, -1.5, 30.0};
        double expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gemv_expected_d('N', m, n, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1], incy);

        cblas_dgemv(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, alpha, a, lda, &x_storage[1], incx, beta, &y_storage[1],
                    incy);
        assert_vector_close_d(&y_storage[1], &expected_storage[1], 2, incy, 1.0e-12, "offset-subset");
        ASSERT_EQ_DBL(y_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard y[0]");
        ASSERT_EQ_DBL(y_storage[2], expected_storage[2], 1.0e-12, "offset-subset guard y[2]");
        ASSERT_EQ_DBL(y_storage[4], expected_storage[4], 1.0e-12, "offset-subset guard y[4]");
    }
}

int main(void) {
    srand(42);
    test_dgemv_no_transpose_with_beta();
    test_dgemv_transpose_negative_strides();
    test_dgemv_zero_alpha_scales_y_only();
    test_dgemv_row_major_no_transpose();
    test_dgemv_zero_dimension_quick_return_leaves_y_unchanged();
    test_dgemv_offset_subset_windows();
    print_test_summary("dgemv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

