#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex symmetric_matrix_entry(const float_complex *a, int lda, int lower, int row, int col) {
    if (lower) {
        return (row >= col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }
    return (row <= col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_vector_close_f(const float_complex *actual, const float_complex *expected, int n, int incy,
                                  float tol, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        assert_complex_close_f(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void apply_symv_expected_f(char uplo, int n, float_complex alpha, const float_complex *a, int lda,
                                  const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        float_complex sum = fc(0.0F, 0.0F);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_matrix_entry(a, lda, lower, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_csymv_upper_is_symmetric_not_hermitian(void) {
    TEST_SUITE("CSYMV basic");
    TEST_CASE("cblas_csymv: upper path uses symmetric, not Hermitian, off-diagonals");
    {
        float_complex a[9] = {fc(2.0F, 1.0F),   fc(10.0F, 10.0F), fc(11.0F, 11.0F), fc(1.0F, 2.0F), fc(3.0F, -1.0F),
                              fc(12.0F, 12.0F), fc(-2.0F, 1.5F),  fc(0.5F, -0.25F), fc(4.0F, 2.0F)};
        float_complex x[3] = {fc(1.0F, -1.0F), fc(2.0F, 0.5F), fc(-0.25F, 3.0F)};
        float_complex y[3] = {fc(1.0F, 2.0F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F)};
        float_complex expected[3];
        float_complex hermitian_like[3];

        memcpy(expected, y, sizeof(y));
        memcpy(hermitian_like, y, sizeof(y));
        apply_symv_expected_f('U', 3, fc(1.5F, -0.5F), a, 3, x, 1, fc(-0.25F, 0.75F), expected, 1);

        for (int row = 0; row < 3; ++row) {
            float_complex sum = fc(0.0F, 0.0F);
            for (int col = 0; col < 3; ++col) {
                float_complex entry;
                if (row <= col) {
                    entry = a[row + (col * 3)];
                } else {
                    entry = conjf(a[col + (row * 3)]);
                }
                sum += entry * x[col];
            }
            hermitian_like[row] = (fc(1.5F, -0.5F) * sum) + (fc(-0.25F, 0.75F) * hermitian_like[row]);
        }

        cblas_csymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(1.5F, -0.5F), a, 3, x, 1, fc(-0.25F, 0.75F), y, 1);

        assert_vector_close_f(y, expected, 3, 1, 1.0e-5F, "upper symmetric");
        ASSERT_TRUE(fabsf(crealf(expected[1]) - crealf(hermitian_like[1])) > 1.0e-4F ||
                        fabsf(cimagf(expected[1]) - cimagf(hermitian_like[1])) > 1.0e-4F,
                    "CSYMV must not conjugate mirrored off-diagonals");
    }
}

static void test_csymv_lower_negative_strides(void) {
    TEST_CASE("cblas_csymv: lower path supports negative strides");
    {
        float_complex a[9] = {fc(2.0F, 1.0F),   fc(1.0F, -2.0F),  fc(-1.5F, 0.75F), fc(13.0F, 13.0F), fc(3.0F, -1.0F),
                              fc(0.25F, -1.0F), fc(14.0F, 14.0F), fc(15.0F, 15.0F), fc(4.0F, 2.0F)};
        float_complex x[3] = {fc(3.0F, -1.0F), fc(-2.0F, 0.5F), fc(1.0F, 2.0F)};
        float_complex y[3] = {fc(1.0F, -3.0F), fc(2.0F, 4.0F), fc(-0.5F, 1.5F)};
        float_complex expected[3];

        memcpy(expected, y, sizeof(y));
        apply_symv_expected_f('L', 3, fc(-0.5F, 1.25F), a, 3, x, -1, fc(0.5F, -0.25F), expected, -1);

        cblas_csymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(-0.5F, 1.25F), a, 3, x, -1, fc(0.5F, -0.25F), y, -1);
        assert_vector_close_f(y, expected, 3, -1, 1.0e-5F, "lower neg stride");
    }
}

static void test_csymv_row_major_flips_uplo(void) {
    TEST_CASE("cblas_csymv: row-major matches flipped uplo");
    {
        float_complex x[3] = {fc(1.0F, -0.5F), fc(-2.0F, 3.0F), fc(0.75F, 1.25F)};
        float_complex y_col[3] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(-3.0F, 0.5F)};
        float_complex y_row[3];
        float_complex a_lower[9] = {fc(2.0F, 7.0F),   fc(1.0F, 0.5F),   fc(-1.0F, 2.0F),
                                    fc(16.0F, 16.0F), fc(4.0F, -6.0F),  fc(3.0F, -0.25F),
                                    fc(17.0F, 17.0F), fc(18.0F, 18.0F), fc(5.0F, 9.0F)};

        memcpy(y_row, y_col, sizeof(y_col));
        cblas_csymv(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, fc(1.0F, 0.25F), a_lower, 3, x, 1, fc(0.0F, 0.0F), y_col, 1);
        cblas_csymv(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, fc(1.0F, 0.25F), a_lower, 3, x, 1, fc(0.0F, 0.0F), y_row, 1);
        assert_vector_close_f(y_row, y_col, 3, 1, 1.0e-5F, "row-major flip");
    }
}

static void test_csymv_zero_dimension_noop(void) {
    TEST_CASE("cblas_csymv: zero dimension leaves y unchanged");
    {
        float_complex a[4] = {fc(NAN, -INFINITY), fc(10.0F, 10.0F), fc(1.0F, 2.0F), fc(INFINITY, NAN)};
        float_complex x[2] = {fc(NAN, -INFINITY), fc(INFINITY, NAN)};
        float_complex y[2] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY)};
        float_complex original[2] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY)};

        cblas_csymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, fc(1.5F, -0.5F), a, 2, x, 1, fc(-0.25F, 0.75F), y, 1);
        ASSERT_TRUE(compare_complex_float_array_ieee(y, original, 2, 0.0F), "zero-dimension");
    }
}

static void test_csymv_offset_subset_windows(void) {
    TEST_CASE("cblas_csymv: offset subset uses only embedded x and y windows");
    {
        float_complex a_storage[25] = {
            fc(10.0F, 0.0F), fc(11.0F, 0.0F), fc(12.0F, 0.0F), fc(13.0F, 0.0F), fc(14.0F, 0.0F),
            fc(20.0F, 0.0F), fc(21.0F, 1.0F), fc(22.0F, 1.0F), fc(23.0F, 1.0F), fc(24.0F, 1.0F),
            fc(30.0F, 0.0F), fc(31.0F, 2.0F), fc(32.0F, 2.0F), fc(33.0F, 2.0F), fc(34.0F, 2.0F),
            fc(40.0F, 0.0F), fc(41.0F, 3.0F), fc(42.0F, 3.0F), fc(43.0F, 3.0F), fc(44.0F, 3.0F),
            fc(50.0F, 0.0F), fc(51.0F, 4.0F), fc(52.0F, 4.0F), fc(53.0F, 4.0F), fc(54.0F, 4.0F)};
        float_complex x_storage[7] = {fc(90.0F, 0.0F), fc(1.0F, -1.0F),  fc(80.0F, 0.0F), fc(2.0F, 0.5F),
                                      fc(70.0F, 0.0F), fc(-0.25F, 3.0F), fc(60.0F, 0.0F)};
        float_complex y_storage[7] = {fc(50.0F, 0.0F), fc(1.0F, 2.0F),  fc(40.0F, 0.0F), fc(-2.0F, 1.0F),
                                      fc(30.0F, 0.0F), fc(0.5F, -1.5F), fc(20.0F, 0.0F)};
        float_complex expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_symv_expected_f('U', 3, fc(1.5F, -0.5F), &a_storage[6], 5, &x_storage[1], 2, fc(-0.25F, 0.75F),
                              &expected_storage[1], 2);

        cblas_csymv(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, fc(1.5F, -0.5F), &a_storage[6], 5, &x_storage[1], 2,
                    fc(-0.25F, 0.75F), &y_storage[1], 2);
        assert_vector_close_f(&y_storage[1], &expected_storage[1], 3, 2, 1.0e-5F, "offset-subset");
        assert_complex_close_f(y_storage[0], expected_storage[0], 1.0e-6F, "offset-subset guard y[0]");
        assert_complex_close_f(y_storage[2], expected_storage[2], 1.0e-6F, "offset-subset guard y[2]");
        assert_complex_close_f(y_storage[4], expected_storage[4], 1.0e-6F, "offset-subset guard y[4]");
        assert_complex_close_f(y_storage[6], expected_storage[6], 1.0e-6F, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_csymv_upper_is_symmetric_not_hermitian();
    test_csymv_lower_negative_strides();
    test_csymv_row_major_flips_uplo();
    test_csymv_zero_dimension_noop();
    test_csymv_offset_subset_windows();
    print_test_summary("csymv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
