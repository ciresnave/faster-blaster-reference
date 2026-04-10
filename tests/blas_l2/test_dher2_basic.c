
#include "../test_common.h"
#include <stdio.h>
#include <string.h>

extern void cblas_dher2(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy, double *a,
                        int lda);

static void apply_her2_expected_d(char uplo, int n, double alpha, const double *x, int incx, const double *y, int incy,
                                  double *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;
    int y_j_index = y_start;

    for (int j = 0; j < n; ++j) {
        double temp1 = alpha * y[y_j_index];
        double temp2 = alpha * x[x_j_index];
        int x_i_index = upper ? x_start : x_j_index;
        int y_i_index = upper ? y_start : y_j_index;
        int i_begin = upper ? 0 : j;
        int i_end = upper ? (j + 1) : n;

        for (int i = i_begin; i < i_end; ++i) {
            a[i + (j * lda)] += (x[x_i_index] * temp1) + (y[y_i_index] * temp2);
            x_i_index += incx;
            y_i_index += incy;
        }

        x_j_index += incx;
        y_j_index += incy;
    }
}

static void assert_matrix_close_d(const double *actual, const double *expected, int n, int lda, double tol,
                                  const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            ASSERT_EQ_DBL(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void test_dher2_upper_general_case(void) {
    TEST_SUITE("DHER2 basic");
    TEST_CASE("cblas_dher2: upper stored-triangle update matches explicit symmetric rank-2 update");
    {
        double x[3] = {1.0, -2.0, 0.5};
        double y[3] = {-0.5, 3.0, 1.25};
        double a[9] = {1.0, 7.0, 8.0, 2.0, 3.0, 9.0, -1.0, 4.0, 5.0};
        double expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('U', 3, 1.25, x, 1, y, 1, expected, 3);

        cblas_dher2('U', 3, 1.25, x, 1, y, 1, a, 3);
        assert_matrix_close_d(a, expected, 3, 3, 1.0e-12, "upper");
    }
}

static void test_dher2_lower_negative_strides(void) {
    TEST_CASE("cblas_dher2: lower stored-triangle update supports negative strides");
    {
        double x[3] = {2.0, -1.0, 0.5};
        double y[3] = {1.5, -2.0, 3.0};
        double a[9] = {1.0, 7.0, 8.0, 2.0, 3.0, 9.0, -1.0, 4.0, 5.0};
        double expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_d('L', 3, -0.75, x, -1, y, -1, expected, 3);

        cblas_dher2('L', 3, -0.75, x, -1, y, -1, a, 3);
        assert_matrix_close_d(a, expected, 3, 3, 1.0e-12, "lower neg stride");
    }
}

static void test_dher2_zero_alpha_noop(void) {
    TEST_CASE("cblas_dher2: zero alpha is a no-op");
    {
        double x[2] = {1.0, 2.0};
        double y[2] = {-1.0, 3.0};
        double a[4] = {1.0, 3.0, 5.0, 7.0};
        double expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_dher2('U', 2, 0.0, x, 1, y, 1, a, 2);
        assert_matrix_close_d(a, expected, 2, 2, 0.0, "zero alpha");
    }
}

int main(void) {
    srand(42);
    test_dher2_upper_general_case();
    test_dher2_lower_negative_strides();
    test_dher2_zero_alpha_noop();
    print_test_summary("dher2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

