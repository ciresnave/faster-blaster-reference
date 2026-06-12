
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

static void test_dher2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_dher2: zero dimension quick return leaves matrix unchanged");
    {
        double x[2] = {NAN, INFINITY};
        double y[2] = {-INFINITY, NAN};
        double a[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
        double expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};

        cblas_dher2('U', 0, 1.25, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_double_array_ieee(a, expected, 4, 0.0), "zero dimension");
    }
}

static void test_dher2_offset_subset_windows(void) {
    TEST_CASE("cblas_dher2: offset subset uses only embedded x/y windows and submatrix");
    {
        double alpha = 1.25;
        double x_storage[7] = {90.0, 1.0, 80.0, -2.0, 70.0, 0.5, 60.0};
        double y_storage[7] = {95.0, -0.5, 85.0, 3.0, 75.0, 1.25, 65.0};
        double a_storage[25] = {10.0, 11.0, 12.0, 13.0, 14.0, 20.0, 21.0, 22.0, 23.0, 24.0, 30.0, 31.0, 32.0,
                                33.0, 34.0, 40.0, 41.0, 42.0, 43.0, 44.0, 50.0, 51.0, 52.0, 53.0, 54.0};
        double expected_storage[25];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_her2_expected_d('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &expected_storage[6], 5);

        cblas_dher2('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &a_storage[6], 5);
        assert_matrix_close_d(&a_storage[6], &expected_storage[6], 3, 5, 1.0e-12, "offset-subset");
        ASSERT_EQ_DBL(a_storage[0], expected_storage[0], 1.0e-12, "offset-subset guard A(0,0)");
        ASSERT_EQ_DBL(a_storage[4], expected_storage[4], 1.0e-12, "offset-subset guard A(4,0)");
        ASSERT_EQ_DBL(a_storage[20], expected_storage[20], 1.0e-12, "offset-subset guard A(0,4)");
        ASSERT_EQ_DBL(a_storage[24], expected_storage[24], 1.0e-12, "offset-subset guard A(4,4)");
    }
}

int main(void) {
    srand(42);
    test_dher2_upper_general_case();
    test_dher2_lower_negative_strides();
    test_dher2_zero_alpha_noop();
    test_dher2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_dher2_offset_subset_windows();
    print_test_summary("dher2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

