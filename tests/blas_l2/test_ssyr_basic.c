#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

static void assert_stored_triangle_close_f(const float *actual, const float *expected, int n, int lda, int lower,
                                           float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s A[%d,%d]", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * lda)], tol, label);
        }
    }
}

static void apply_syr_expected_f(char uplo, int n, float alpha, const float *x, int incx, float *a, int lda) {
    int lower = (uplo == 'L' || uplo == 'l');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int col = 0; col < n; ++col) {
        int row_start = lower ? col : 0;
        int row_end = lower ? (n - 1) : col;

        for (int row = row_start; row <= row_end; ++row) {
            a[row + (col * lda)] += alpha * x[x_start + (row * incx)] * x[x_start + (col * incx)];
        }
    }
}

static void test_ssyr_upper_updates_stored_triangle(void) {
    TEST_SUITE("SSYR basic");
    TEST_CASE("cblas_ssyr: upper update modifies only the stored symmetric triangle");
    {
        float a[9] = {1.0F, 50.0F, 51.0F, 2.0F, 3.0F, 52.0F, -4.0F, 0.75F, 5.0F};
        float expected[9];
        float x[3] = {1.0F, -0.5F, 2.5F};

        memcpy(expected, a, sizeof(a));
        apply_syr_expected_f('U', 3, 0.75F, x, 1, expected, 3);

        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 0.75F, x, 1, a, 3);
        assert_stored_triangle_close_f(a, expected, 3, 3, 0, 1.0e-6F, "upper update");
    }
}

static void test_ssyr_lower_negative_stride(void) {
    TEST_CASE("cblas_ssyr: lower update supports negative incx");
    {
        float a[9] = {2.0F, 1.0F, -2.0F, 60.0F, 4.0F, 0.25F, 61.0F, 62.0F, 6.0F};
        float expected[9];
        float x[3] = {3.0F, -2.0F, 1.0F};

        memcpy(expected, a, sizeof(a));
        apply_syr_expected_f('L', 3, -1.0F, x, -1, expected, 3);

        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, -1.0F, x, -1, a, 3);
        assert_stored_triangle_close_f(a, expected, 3, 3, 1, 1.0e-6F, "lower neg stride");
    }
}

static void test_ssyr_row_major_flips_uplo(void) {
    TEST_CASE("cblas_ssyr: row-major matches flipped uplo");
    {
        float a_col[9] = {2.0F, 1.5F, -1.0F, 70.0F, 3.0F, 0.5F, 71.0F, 72.0F, 4.0F};
        float a_row[9];
        float x[3] = {0.5F, -1.5F, 3.0F};

        memcpy(a_row, a_col, sizeof(a_col));
        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1.25F, x, 1, a_col, 3);
        cblas_ssyr(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1.25F, x, 1, a_row, 3);
        assert_stored_triangle_close_f(a_row, a_col, 3, 3, 1, 1.0e-6F, "row-major flip");
    }
}

static void test_ssyr_zero_alpha_noop(void) {
    TEST_CASE("cblas_ssyr: zero alpha leaves matrix unchanged");
    {
        float a[4] = {1.0F, 80.0F, -3.0F, 4.0F};
        float original[4];
        float x[2] = {2.0F, -1.0F};

        memcpy(original, a, sizeof(a));
        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0.0F, x, 1, a, 2);
        assert_stored_triangle_close_f(a, original, 2, 2, 0, 1.0e-6F, "zero alpha");
    }
}

static void test_ssyr_zero_dimension_quick_return_leaves_matrix_unchanged(void) {
    TEST_CASE("cblas_ssyr: zero dimension quick return leaves matrix unchanged");
    {
        float a[4] = {NAN, 80.0F, -0.0F, INFINITY};
        float original[4] = {NAN, 80.0F, -0.0F, INFINITY};
        float x[2] = {NAN, INFINITY};

        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 0.75F, x, 1, a, 2);
        ASSERT_TRUE(compare_float_array_ieee(a, original, 4, 0.0F), "zero dimension");
    }
}

static void test_ssyr_offset_vector_updates_only_target_triangle(void) {
    TEST_CASE("cblas_ssyr: offset vector and embedded matrix window update only target triangle");
    {
        int n = 2;
        int lda = 4;
        int incx = 2;
        float alpha = -1.0F;
        float x_storage[5] = {-9.0F, 3.0F, 8.0F, -2.0F, 7.0F};
        float a_storage[12] = {50.0F, 0.0F, 1.0F, 51.0F, 52.0F, 2.0F, 3.0F, 53.0F, 54.0F, 60.0F, 4.0F, 55.0F};
        float expected_storage[12];

        memcpy(expected_storage, a_storage, sizeof(a_storage));
        apply_syr_expected_f('L', n, alpha, &x_storage[1], incx, &expected_storage[1], lda);

        cblas_ssyr(CBLAS_COL_MAJOR, CBLAS_LOWER, n, alpha, &x_storage[1], incx, &a_storage[1], lda);

        assert_stored_triangle_close_f(&a_storage[1], &expected_storage[1], n, lda, 1, 1.0e-6F, "offset window");
        ASSERT_EQ_FLT(a_storage[0], 50.0F, 1.0e-6F, "a guard 0");
        ASSERT_EQ_FLT(a_storage[3], 51.0F, 1.0e-6F, "a guard 3");
        ASSERT_EQ_FLT(a_storage[4], 52.0F, 1.0e-6F, "a guard 4");
        ASSERT_EQ_FLT(a_storage[7], 53.0F, 1.0e-6F, "a guard 7");
        ASSERT_EQ_FLT(a_storage[8], 54.0F, 1.0e-6F, "a guard 8");
        ASSERT_EQ_FLT(a_storage[9], 60.0F, 1.0e-6F, "a untouched upper entry");
        ASSERT_EQ_FLT(a_storage[11], 55.0F, 1.0e-6F, "a guard 11");
        ASSERT_EQ_FLT(x_storage[0], -9.0F, 1.0e-6F, "x guard before");
        ASSERT_EQ_FLT(x_storage[4], 7.0F, 1.0e-6F, "x guard after");
    }
}

int main(void) {
    srand(42);
    test_ssyr_upper_updates_stored_triangle();
    test_ssyr_lower_negative_stride();
    test_ssyr_row_major_flips_uplo();
    test_ssyr_zero_alpha_noop();
    test_ssyr_zero_dimension_quick_return_leaves_matrix_unchanged();
    test_ssyr_offset_vector_updates_only_target_triangle();
    print_test_summary("ssyr basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

