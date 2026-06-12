#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static void apply_her2_expected_f(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                  const float_complex *y, int incy, float_complex *a, int lda) {
    float_complex alpha_conj = conjf(alpha);
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;
    int x_i_index = x_start;
    int y_i_index = y_start;
    int upper = (uplo == 'U' || uplo == 'u');

    for (int i = 0; i < n; ++i) {
        float_complex x_i = x[x_i_index];
        float_complex y_i = y[y_i_index];
        int x_j_index = upper ? x_i_index : x_start;
        int y_j_index = upper ? y_i_index : y_start;
        int j_begin = upper ? i : 0;
        int j_end = upper ? n : (i + 1);

        for (int j = j_begin; j < j_end; ++j) {
            int a_index = i + (j * lda);
            float_complex update = (alpha * x_i * conjf(y[y_j_index])) + (alpha_conj * y_i * conjf(x[x_j_index]));

            if (i == j) {
                a[a_index] = fc(crealf(a[a_index]) + crealf(update), 0.0F);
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

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int n, int lda, float tol,
                                  const char *label_prefix) {
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            char label[96];
            snprintf(label, sizeof(label), "%s A(%d,%d)", label_prefix, i, j);
            assert_complex_close_f(actual[i + (j * lda)], expected[i + (j * lda)], tol, label);
        }
    }
}

static void test_cher2_upper_general_case(void) {
    TEST_SUITE("CHER2 basic");
    TEST_CASE("cblas_cher2: upper triangle general update");
    {
        float_complex alpha = fc(1.0F, 2.0F);
        float_complex x[2] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F)};
        float_complex y[2] = {fc(-0.5F, 1.0F), fc(3.0F, -2.0F)};
        float_complex a[4] = {fc(2.0F, 5.0F), fc(8.0F, 3.0F), fc(1.0F, -4.0F), fc(6.0F, -7.0F)};
        float_complex expected[4];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('U', 2, alpha, x, 1, y, 1, expected, 2);

        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, a, 2);

        assert_matrix_close_f(a, expected, 2, 2, 1.0e-5F, "upper");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "A(0,0) imag cleared");
        ASSERT_EQ_FLT(cimagf(a[3]), 0.0F, 1.0e-6F, "A(1,1) imag cleared");
    }
}

static void test_cher2_lower_negative_strides(void) {
    TEST_CASE("cblas_cher2: lower triangle supports negative strides");
    {
        float_complex alpha = fc(-0.75F, 0.5F);
        float_complex x[3] = {fc(2.0F, -1.0F), fc(-1.0F, 0.25F), fc(0.5F, 1.5F)};
        float_complex y[3] = {fc(1.5F, 0.5F), fc(-2.0F, -1.0F), fc(3.0F, 0.25F)};
        float_complex a[9] = {fc(1.0F, 3.0F), fc(7.0F, 1.0F),  fc(8.0F, -2.0F), fc(2.0F, -1.0F), fc(4.0F, 5.0F),
                              fc(9.0F, 0.5F), fc(-3.0F, 2.0F), fc(6.0F, -4.0F), fc(5.0F, -6.0F)};
        float_complex expected[9];

        memcpy(expected, a, sizeof(a));
        apply_her2_expected_f('L', 3, alpha, x, -1, y, -1, expected, 3);

        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, -1, y, -1, a, 3);

        assert_matrix_close_f(a, expected, 3, 3, 1.0e-5F, "lower neg stride");
        ASSERT_EQ_FLT(cimagf(a[0]), 0.0F, 1.0e-6F, "A(0,0) imag cleared lower");
        ASSERT_EQ_FLT(cimagf(a[4]), 0.0F, 1.0e-6F, "A(1,1) imag cleared lower");
        ASSERT_EQ_FLT(cimagf(a[8]), 0.0F, 1.0e-6F, "A(2,2) imag cleared lower");
    }
}

static void test_cher2_zero_alpha_noop(void) {
    TEST_CASE("cblas_cher2: zero alpha is a no-op");
    {
        float_complex alpha = fc(0.0F, 0.0F);
        float_complex x[2] = {fc(1.0F, 2.0F), fc(3.0F, 4.0F)};
        float_complex y[2] = {fc(-1.0F, 1.0F), fc(2.0F, -2.0F)};
        float_complex a[4] = {fc(1.0F, 2.0F), fc(3.0F, 4.0F), fc(5.0F, 6.0F), fc(7.0F, 8.0F)};
        float_complex expected[4];

        memcpy(expected, a, sizeof(a));
        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, alpha, x, 1, y, 1, a, 2);
        assert_matrix_close_f(a, expected, 2, 2, 0.0F, "zero alpha");
    }
}

static void test_cher2_row_major_flips_uplo(void) {
    TEST_CASE("cblas_cher2: row-major update matches flipped uplo");
    {
        float_complex alpha = fc(1.25F, -0.75F);
        float_complex x[3] = {fc(1.0F, -2.0F), fc(0.5F, 1.5F), fc(-3.0F, 0.25F)};
        float_complex y[3] = {fc(-0.5F, 1.0F), fc(2.0F, -1.5F), fc(0.75F, 2.5F)};
        float_complex a_col[9] = {fc(1.0F, 4.0F),  fc(-2.0F, 1.0F), fc(5.0F, -3.0F), fc(0.5F, -2.5F), fc(3.0F, 6.0F),
                                  fc(-1.0F, 5.0F), fc(4.0F, -1.5F), fc(2.5F, 0.25F), fc(-2.0F, 7.0F)};
        float_complex a_row[9];

        memcpy(a_row, a_col, sizeof(a_col));

        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, alpha, x, 1, y, 1, a_col, 3);
        cblas_cher2(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, alpha, x, 1, y, 1, a_row, 3);

        assert_matrix_close_f(a_row, a_col, 3, 3, 1.0e-5F, "row-major");
        ASSERT_EQ_FLT(cimagf(a_row[0]), 0.0F, 1.0e-6F, "row-major A(0,0) imag cleared");
        ASSERT_EQ_FLT(cimagf(a_row[4]), 0.0F, 1.0e-6F, "row-major A(1,1) imag cleared");
        ASSERT_EQ_FLT(cimagf(a_row[8]), 0.0F, 1.0e-6F, "row-major A(2,2) imag cleared");
    }
}

static void test_cher2_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_cher2: zero-dimension quick return leaves matrix unchanged");
    {
        float_complex alpha = fc(1.25F, -0.75F);
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[2] = {fc(-INFINITY, NAN), fc(NAN, INFINITY)};
        float_complex a[4] = {fc(NAN, -0.0F), fc(3.0F, 4.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex expected[4] = {fc(NAN, -0.0F), fc(3.0F, 4.0F), fc(INFINITY, -INFINITY),
                                     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, alpha, x, 1, y, 1, a, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected, 4, 0.0F), "zero dimension");
    }
}

static void test_cher2_offset_submatrix_window_matches_expected(void) {
    TEST_CASE("cblas_cher2: offset x/y windows and embedded submatrix match expected result");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        int incy = 2;
        float_complex alpha = fc(1.25F, -0.75F);
        float_complex x_storage[5] = {fc(-9.0F, 1.0F), fc(2.0F, -1.0F), fc(8.0F, -3.0F), fc(-1.5F, 0.5F),
                                      fc(7.0F, 4.0F)};
        float_complex y_storage[5] = {fc(-8.0F, 2.0F), fc(1.0F, -3.0F), fc(6.0F, -4.0F), fc(0.5F, 2.5F),
                                      fc(5.0F, 3.0F)};
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(3.0F, -7.0F), fc(41.0F, 1.0F), fc(42.0F, 2.0F),
                                       fc(43.0F, 3.0F), fc(2.0F, 1.5F),  fc(-1.0F, 8.0F), fc(44.0F, 4.0F),
                                       fc(45.0F, 5.0F), fc(51.0F, 0.0F)};
        float_complex expected_storage[10];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_her2_expected_f('U', n, alpha, &x_storage[1], incx, &y_storage[1], incy, &expected_storage[1], lda);

        cblas_cher2(CBLAS_COL_MAJOR, CBLAS_UPPER, n, alpha, &x_storage[1], incx, &y_storage[1], incy, &a_storage[1],
                    lda);

        assert_matrix_close_f(&a_storage[1], &expected_storage[1], n, lda, 1.0e-5F, "offset window");
        ASSERT_EQ_FLT(cimagf(a_storage[1]), 0.0F, 1.0e-6F, "offset A(0,0) imag cleared");
        ASSERT_EQ_FLT(cimagf(a_storage[6]), 0.0F, 1.0e-6F, "offset A(1,1) imag cleared");
        assert_complex_close_f(a_storage[0], fc(50.0F, 0.0F), 1.0e-6F, "a guard before");
        assert_complex_close_f(a_storage[2], fc(41.0F, 1.0F), 1.0e-6F, "a pad 1");
        assert_complex_close_f(a_storage[3], fc(42.0F, 2.0F), 1.0e-6F, "a pad 2");
        assert_complex_close_f(a_storage[4], fc(43.0F, 3.0F), 1.0e-6F, "a pad 3");
        assert_complex_close_f(a_storage[7], fc(44.0F, 4.0F), 1.0e-6F, "a pad 4");
        assert_complex_close_f(a_storage[8], fc(45.0F, 5.0F), 1.0e-6F, "a pad 5");
        assert_complex_close_f(a_storage[9], fc(51.0F, 0.0F), 1.0e-6F, "a guard after");
        assert_complex_close_f(x_storage[0], fc(-9.0F, 1.0F), 1.0e-6F, "x guard before");
        assert_complex_close_f(x_storage[4], fc(7.0F, 4.0F), 1.0e-6F, "x guard after");
        assert_complex_close_f(y_storage[0], fc(-8.0F, 2.0F), 1.0e-6F, "y guard before");
        assert_complex_close_f(y_storage[4], fc(5.0F, 3.0F), 1.0e-6F, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_cher2_upper_general_case();
    test_cher2_lower_negative_strides();
    test_cher2_zero_alpha_noop();
    test_cher2_row_major_flips_uplo();
    test_cher2_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_cher2_offset_submatrix_window_matches_expected();
    print_test_summary("cher2 basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
