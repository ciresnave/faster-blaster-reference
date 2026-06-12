#ifndef TESTS_BLAS_L2_GBMV_REAL_TEST_TEMPLATE_H
#define TESTS_BLAS_L2_GBMV_REAL_TEST_TEMPLATE_H

#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

#ifndef GBMV_REAL_TYPE
#error "GBMV_REAL_TYPE must be defined before including gbmv_real_test_template.h"
#endif
/* TESTS_BLAS_L2_GBMV_REAL_TEST_TEMPLATE_H */

#ifndef GBMV_REAL_LITERAL
#error "GBMV_REAL_LITERAL must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_ASSERT_EQ
#error "GBMV_REAL_ASSERT_EQ must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_ASSERT_IEEE_EQ
#error "GBMV_REAL_ASSERT_IEEE_EQ must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_TOL
#error "GBMV_REAL_TOL must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_CBLAS
#error "GBMV_REAL_CBLAS must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_SUITE_NAME
#error "GBMV_REAL_SUITE_NAME must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_SUMMARY_NAME
#error "GBMV_REAL_SUMMARY_NAME must be defined before including gbmv_real_test_template.h"
#endif

#ifndef GBMV_REAL_LABEL
#error "GBMV_REAL_LABEL must be defined before including gbmv_real_test_template.h"
#endif

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static GBMV_REAL_TYPE band_at_real(int m, int n, int kl, int ku, const GBMV_REAL_TYPE *a, int lda, int row, int col) {
    if (row < 0 || row >= m || col < 0 || col >= n) {
        return GBMV_REAL_LITERAL(0.0);
    }
    if (row < col - ku || row > col + kl) {
        return GBMV_REAL_LITERAL(0.0);
    }
    return a[(ku + row - col) + (col * lda)];
}

static void assert_vector_close_real(const GBMV_REAL_TYPE *actual, const GBMV_REAL_TYPE *expected, int n, int inc,
                                     GBMV_REAL_TYPE tol, const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        GBMV_REAL_ASSERT_EQ(actual[index], expected[index], tol, label);
        index += inc;
    }
}

static void assert_vector_ieee_equal_real(const GBMV_REAL_TYPE *actual, const GBMV_REAL_TYPE *expected, int n, int inc,
                                          const char *label_prefix) {
    int index = (inc > 0) ? 0 : (1 - n) * inc;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", label_prefix, i);
        GBMV_REAL_ASSERT_IEEE_EQ(actual[index], expected[index], label);
        index += inc;
    }
}

static void apply_gbmv_expected_real(char trans, int m, int n, int kl, int ku, GBMV_REAL_TYPE alpha,
                                     const GBMV_REAL_TYPE *a, int lda, const GBMV_REAL_TYPE *x, int incx,
                                     GBMV_REAL_TYPE beta, GBMV_REAL_TYPE *y, int incy) {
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

    if (alpha == GBMV_REAL_LITERAL(0.0)) {
        return;
    }

    if (!transpose) {
        y_index = y_start;
        for (int row = 0; row < m; ++row) {
            GBMV_REAL_TYPE sum = GBMV_REAL_LITERAL(0.0);
            int col_begin = (row - kl > 0) ? (row - kl) : 0;
            int col_end = (row + ku < n) ? (row + ku) : (n - 1);
            int x_index = x_start + (col_begin * incx);

            for (int col = col_begin; col <= col_end; ++col) {
                sum += band_at_real(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    } else {
        y_index = y_start;
        for (int col = 0; col < n; ++col) {
            GBMV_REAL_TYPE sum = GBMV_REAL_LITERAL(0.0);
            int row_begin = (col - ku > 0) ? (col - ku) : 0;
            int row_end = (col + kl < m) ? (col + kl) : (m - 1);
            int x_index = x_start + (row_begin * incx);

            for (int row = row_begin; row <= row_end; ++row) {
                sum += band_at_real(m, n, kl, ku, a, lda, row, col) * x[x_index];
                x_index += incx;
            }

            y[y_index] += alpha * sum;
            y_index += incy;
        }
    }
}

static void test_no_transpose_banded_layout(void) {
    TEST_SUITE(GBMV_REAL_SUITE_NAME);
    TEST_CASE(GBMV_REAL_LABEL ": no-transpose respects band storage layout");
    {
        int m = 4;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(1.25);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(-0.5);
        GBMV_REAL_TYPE a[16] = {
            GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(0.0), GBMV_REAL_LITERAL(7.0),  GBMV_REAL_LITERAL(8.0),
            GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(3.0), GBMV_REAL_LITERAL(4.0),  GBMV_REAL_LITERAL(5.0),
            GBMV_REAL_LITERAL(1.0),  GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(-1.0), GBMV_REAL_LITERAL(6.0),
            GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(9.0), GBMV_REAL_LITERAL(10.0), GBMV_REAL_LITERAL(0.0)};
        GBMV_REAL_TYPE x[4] = {GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(0.25),
                               GBMV_REAL_LITERAL(3.0)};
        GBMV_REAL_TYPE y[4] = {GBMV_REAL_LITERAL(0.5), GBMV_REAL_LITERAL(-1.0), GBMV_REAL_LITERAL(2.0),
                               GBMV_REAL_LITERAL(-0.75)};
        GBMV_REAL_TYPE expected[4];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_real('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_real(y, expected, 4, incy, GBMV_REAL_TOL, "no-transpose");
    }
}

static void test_transpose_negative_strides(void) {
    TEST_CASE(GBMV_REAL_LABEL ": transpose handles negative strides");
    {
        int m = 4;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = -1;
        int incy = -1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(-1.25);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(0.25);
        GBMV_REAL_TYPE a[9] = {GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(4.0), GBMV_REAL_LITERAL(5.0),
                               GBMV_REAL_LITERAL(1.0),  GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(6.0),
                               GBMV_REAL_LITERAL(-3.0), GBMV_REAL_LITERAL(3.5), GBMV_REAL_LITERAL(0.0)};
        GBMV_REAL_TYPE x[4] = {GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(-1.5), GBMV_REAL_LITERAL(0.75),
                               GBMV_REAL_LITERAL(-0.25)};
        GBMV_REAL_TYPE y[3] = {GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(0.25)};
        GBMV_REAL_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_real('T', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_real(y, expected, 3, incy, GBMV_REAL_TOL, "transpose");
    }
}

static void test_zero_alpha_scales_y_only(void) {
    TEST_CASE(GBMV_REAL_LABEL ": zero alpha only applies beta scaling");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 1;
        int incy = 1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(0.0);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(-0.5);
        GBMV_REAL_TYPE a[9] = {GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(4.0), GBMV_REAL_LITERAL(5.0),
                               GBMV_REAL_LITERAL(1.0),  GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(6.0),
                               GBMV_REAL_LITERAL(-3.0), GBMV_REAL_LITERAL(3.5), GBMV_REAL_LITERAL(0.0)};
        GBMV_REAL_TYPE x[3] = {GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(0.25)};
        GBMV_REAL_TYPE y[3] = {GBMV_REAL_LITERAL(1.5), GBMV_REAL_LITERAL(-1.0), GBMV_REAL_LITERAL(0.75)};
        GBMV_REAL_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        apply_gbmv_expected_real('N', m, n, kl, ku, alpha, a, lda, x, incx, beta, expected, incy);

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_real(y, expected, 3, incy, GBMV_REAL_TOL, "zero-alpha");
    }
}

static void test_row_major_flips_transpose_and_bands(void) {
    TEST_CASE(GBMV_REAL_LABEL ": row-major matches flipped transpose and swapped bands");
    {
        int m = 3;
        int n = 4;
        int kl = 1;
        int ku = 2;
        int lda = 4;
        int incx = 1;
        int incy = 1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(0.75);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(-0.5);
        GBMV_REAL_TYPE a[16] = {
            GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(0.0), GBMV_REAL_LITERAL(4.0),  GBMV_REAL_LITERAL(5.0),
            GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(2.0),  GBMV_REAL_LITERAL(6.0),
            GBMV_REAL_LITERAL(-3.0), GBMV_REAL_LITERAL(3.5), GBMV_REAL_LITERAL(7.0),  GBMV_REAL_LITERAL(-1.0),
            GBMV_REAL_LITERAL(8.0),  GBMV_REAL_LITERAL(9.0), GBMV_REAL_LITERAL(10.0), GBMV_REAL_LITERAL(0.0)};
        GBMV_REAL_TYPE x[4] = {GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(0.25),
                               GBMV_REAL_LITERAL(3.0)};
        GBMV_REAL_TYPE y_col[3] = {GBMV_REAL_LITERAL(0.5), GBMV_REAL_LITERAL(-1.0), GBMV_REAL_LITERAL(2.0)};
        GBMV_REAL_TYPE y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_TRANS, n, m, ku, kl, alpha, a, lda, x, incx, beta, y_col, incy);
        GBMV_REAL_CBLAS(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y_row, incy);

        assert_vector_close_real(y_row, y_col, 3, incy, GBMV_REAL_TOL, "row-major");
    }
}

static void test_zero_dimension_leaves_y_unchanged(void) {
    TEST_CASE(GBMV_REAL_LABEL ": zero-dimension quick return leaves y unchanged");
    {
        int m = 0;
        int n = 3;
        int kl = 0;
        int ku = 0;
        int lda = 1;
        int incx = 1;
        int incy = 1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(2.0);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(-1.0);
        GBMV_REAL_TYPE a[1] = {INFINITY};
        GBMV_REAL_TYPE x[3] = {NAN, INFINITY, -INFINITY};
        GBMV_REAL_TYPE y[2] = {NAN, GBMV_REAL_LITERAL(-0.0)};
        GBMV_REAL_TYPE expected[2] = {NAN, GBMV_REAL_LITERAL(-0.0)};

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_ieee_equal_real(y, expected, 2, incy, "zero-dimension");
    }
}

static void test_zero_alpha_and_unit_beta_leave_y_unchanged(void) {
    TEST_CASE(GBMV_REAL_LABEL ": alpha zero and beta one leaves y unchanged");
    {
        int m = 4;
        int n = 4;
        int kl = 0;
        int ku = 0;
        int lda = 1;
        int incx = 1;
        int incy = 1;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(0.0);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(1.0);
        GBMV_REAL_TYPE a[4] = {GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(-3.0), GBMV_REAL_LITERAL(4.0),
                               GBMV_REAL_LITERAL(1.5)};
        GBMV_REAL_TYPE x[4] = {GBMV_REAL_LITERAL(1.0), GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(3.0),
                               GBMV_REAL_LITERAL(-4.0)};
        GBMV_REAL_TYPE y[4] = {GBMV_REAL_LITERAL(0.5), GBMV_REAL_LITERAL(-1.5), GBMV_REAL_LITERAL(2.5),
                               GBMV_REAL_LITERAL(-3.5)};
        GBMV_REAL_TYPE expected[4];

        memcpy(expected, y, sizeof(y));

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, x, incx, beta, y, incy);

        assert_vector_close_real(y, expected, 4, incy, GBMV_REAL_TOL, "alpha-zero-beta-one");
    }
}

static void test_offset_subset_uses_only_embedded_windows(void) {
    TEST_CASE(GBMV_REAL_LABEL ": offset subset uses only embedded x and y windows");
    {
        int m = 3;
        int n = 3;
        int kl = 1;
        int ku = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        GBMV_REAL_TYPE alpha = GBMV_REAL_LITERAL(1.5);
        GBMV_REAL_TYPE beta = GBMV_REAL_LITERAL(-0.5);
        GBMV_REAL_TYPE a[9] = {GBMV_REAL_LITERAL(0.0),  GBMV_REAL_LITERAL(4.0), GBMV_REAL_LITERAL(5.0),
                               GBMV_REAL_LITERAL(1.0),  GBMV_REAL_LITERAL(2.0), GBMV_REAL_LITERAL(6.0),
                               GBMV_REAL_LITERAL(-3.0), GBMV_REAL_LITERAL(3.5), GBMV_REAL_LITERAL(0.0)};
        GBMV_REAL_TYPE x_storage[7] = {GBMV_REAL_LITERAL(90.0), GBMV_REAL_LITERAL(1.0),  GBMV_REAL_LITERAL(80.0),
                                       GBMV_REAL_LITERAL(-2.0), GBMV_REAL_LITERAL(70.0), GBMV_REAL_LITERAL(0.25),
                                       GBMV_REAL_LITERAL(60.0)};
        GBMV_REAL_TYPE y_storage[7] = {GBMV_REAL_LITERAL(50.0), GBMV_REAL_LITERAL(0.5),  GBMV_REAL_LITERAL(40.0),
                                       GBMV_REAL_LITERAL(-1.0), GBMV_REAL_LITERAL(30.0), GBMV_REAL_LITERAL(2.0),
                                       GBMV_REAL_LITERAL(20.0)};
        GBMV_REAL_TYPE expected_storage[7];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_gbmv_expected_real('N', m, n, kl, ku, alpha, a, lda, &x_storage[1], incx, beta, &expected_storage[1],
                                 incy);

        GBMV_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, m, n, kl, ku, alpha, a, lda, &x_storage[1], incx, beta,
                        &y_storage[1], incy);

        assert_vector_close_real(&y_storage[1], &expected_storage[1], m, incy, GBMV_REAL_TOL, "offset-subset");
        GBMV_REAL_ASSERT_EQ(y_storage[0], expected_storage[0], GBMV_REAL_TOL, "offset-subset guard y[0]");
        GBMV_REAL_ASSERT_EQ(y_storage[2], expected_storage[2], GBMV_REAL_TOL, "offset-subset guard y[2]");
        GBMV_REAL_ASSERT_EQ(y_storage[4], expected_storage[4], GBMV_REAL_TOL, "offset-subset guard y[4]");
        GBMV_REAL_ASSERT_EQ(y_storage[6], expected_storage[6], GBMV_REAL_TOL, "offset-subset guard y[6]");
    }
}

int main(void) {
    srand(42);
    test_no_transpose_banded_layout();
    test_transpose_negative_strides();
    test_zero_alpha_scales_y_only();
    test_row_major_flips_transpose_and_bands();
    test_zero_dimension_leaves_y_unchanged();
    test_zero_alpha_and_unit_beta_leave_y_unchanged();
    test_offset_subset_uses_only_embedded_windows();
    print_test_summary(GBMV_REAL_SUMMARY_NAME);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef GBMV_REAL_TYPE
#undef GBMV_REAL_LITERAL
#undef GBMV_REAL_ASSERT_EQ
#undef GBMV_REAL_TOL
#undef GBMV_REAL_CBLAS
#undef GBMV_REAL_SUITE_NAME
#undef GBMV_REAL_SUMMARY_NAME
#undef GBMV_REAL_LABEL

#endif
