
#include "../test_common.h"
#include <stdio.h>
#include <string.h>

extern void cblas_sher2(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy, float *a,
                        int lda);

static void apply_her2_expected_f(char uplo, int n, float alpha, const float *x, int incx, const float *y, int incy,
                                  float *a, int lda) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int upper = (uplo == 'U' || uplo == 'u');
    int x_j_index = x_start;
    int y_j_index = y_start;

    for (int j = 0; j < n; ++j) {
        float temp1 = alpha * y[y_j_index];
        float temp2 = alpha * x[x_j_index];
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

static void assert_matrix_close_f(const float *actual, const float *expected, int n, int lda, float tol,
                                  const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            ASSERT_EQ_FLT(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void test_sher2_upper_general_case(void) {
    TEST_SUITE("SHER2 basic");
    TEST_CASE("cblas_sher2: upper stored-triangle update matches explicit symmetric rank-2 update");
    {
        float x[3] = {1.0f, -2.0f, 0.5f};
        float y[3] = {-0.5f, 3.0f, 1.25f};
        float a[9] = {1.0f, 7.0f, 8.0f, 2.0f, 3.0f, 9.0f, -1.0f, 4.0f, 5.0f};
        float expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('U', 3, 1.25f, x, 1, y, 1, expected, 3);

        cblas_sher2('U', 3, 1.25f, x, 1, y, 1, a, 3);
        assert_matrix_close_f(a, expected, 3, 3, 1.0e-6f, "upper");
    }
}

static void test_sher2_lower_negative_strides(void) {
    TEST_CASE("cblas_sher2: lower stored-triangle update supports negative strides");
    {
        float x[3] = {2.0f, -1.0f, 0.5f};
        float y[3] = {1.5f, -2.0f, 3.0f};
        float a[9] = {1.0f, 7.0f, 8.0f, 2.0f, 3.0f, 9.0f, -1.0f, 4.0f, 5.0f};
        float expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('L', 3, -0.75f, x, -1, y, -1, expected, 3);

        cblas_sher2('L', 3, -0.75f, x, -1, y, -1, a, 3);
        assert_matrix_close_f(a, expected, 3, 3, 1.0e-6f, "lower neg stride");
    }
}

static void test_sher2_zero_alpha_noop(void) {
    TEST_CASE("cblas_sher2: zero alpha is a no-op");
    {
        float x[2] = {1.0f, 2.0f};
        float y[2] = {-1.0f, 3.0f};
        float a[4] = {1.0f, 3.0f, 5.0f, 7.0f};
        float expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_sher2('U', 2, 0.0f, x, 1, y, 1, a, 2);
        assert_matrix_close_f(a, expected, 2, 2, 0.0f, "zero alpha");
    }
}

static void test_sher2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_sher2: zero dimension quick return leaves matrix unchanged");
    {
        float x[2] = {NAN, INFINITY};
        float y[2] = {-INFINITY, NAN};
        float a[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
        float expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};

        cblas_sher2('U', 0, 1.25F, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_float_array_ieee(a, expected, 4, 0.0F), "zero dimension");
    }
}

static void test_sher2_offset_subset_windows(void) {
    TEST_CASE("cblas_sher2: offset subset uses only embedded x/y windows and submatrix");
    {
        float alpha = 1.25F;
        float x_storage[7] = {90.0F, 1.0F, 80.0F, -2.0F, 70.0F, 0.5F, 60.0F};
        float y_storage[7] = {95.0F, -0.5F, 85.0F, 3.0F, 75.0F, 1.25F, 65.0F};
        float a_storage[25] = {10.0F, 11.0F, 12.0F, 13.0F, 14.0F, 20.0F, 21.0F, 22.0F, 23.0F,
                               24.0F, 30.0F, 31.0F, 32.0F, 33.0F, 34.0F, 40.0F, 41.0F, 42.0F,
                               43.0F, 44.0F, 50.0F, 51.0F, 52.0F, 53.0F, 54.0F};
        float expected_storage[25];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_her2_expected_f('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &expected_storage[6], 5);

        cblas_sher2('U', 3, alpha, &x_storage[1], 2, &y_storage[1], 2, &a_storage[6], 5);
        assert_matrix_close_f(&a_storage[6], &expected_storage[6], 3, 5, 1.0e-6F, "offset-subset");
        ASSERT_EQ_FLT(a_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard A(0,0)");
        ASSERT_EQ_FLT(a_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard A(4,0)");
        ASSERT_EQ_FLT(a_storage[20], expected_storage[20], 1.0e-6F, "offset-subset guard A(0,4)");
        ASSERT_EQ_FLT(a_storage[24], expected_storage[24], 1.0e-6F, "offset-subset guard A(4,4)");
    }
}

int main(void) {
    srand(42);
    test_sher2_upper_general_case();
    test_sher2_lower_negative_strides();
    test_sher2_zero_alpha_noop();
    test_sher2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_sher2_offset_subset_windows();
    print_test_summary("sher2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

