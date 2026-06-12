#ifndef TESTS_BLAS_L2_SBMV_REAL_TEST_TEMPLATE_H
#define TESTS_BLAS_L2_SBMV_REAL_TEST_TEMPLATE_H

#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

#ifndef SBMVB_REAL_TYPE
#error "SBMVB_REAL_TYPE must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_LITERAL
#error "SBMVB_REAL_LITERAL must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_ASSERT_EQ
#error "SBMVB_REAL_ASSERT_EQ must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_ASSERT_IEEE_EQ
#error "SBMVB_REAL_ASSERT_IEEE_EQ must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_TOL
#error "SBMVB_REAL_TOL must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_CBLAS
#error "SBMVB_REAL_CBLAS must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_SUITE_NAME
#error "SBMVB_REAL_SUITE_NAME must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_SUMMARY_NAME
#error "SBMVB_REAL_SUMMARY_NAME must be defined before including sbmv_real_test_template.h"
#endif

#ifndef SBMVB_REAL_LABEL
#error "SBMVB_REAL_LABEL must be defined before including sbmv_real_test_template.h"
#endif

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_UPPER = 121, CBLAS_LOWER = 122 };

extern void SBMVB_REAL_CBLAS(int layout, int uplo, int n, int k, SBMVB_REAL_TYPE alpha, const SBMVB_REAL_TYPE *a,
                             int lda, const SBMVB_REAL_TYPE *x, int incx, SBMVB_REAL_TYPE beta, SBMVB_REAL_TYPE *y,
                             int incy);

static SBMVB_REAL_TYPE symmetric_banded_entry_real(const SBMVB_REAL_TYPE *a, int lda, int k, int upper, int row,
                                                   int col) {
    if (upper) {
        if (row <= col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
        if (row > col && (row - col) <= k) {
            return a[(k + col - row) + (row * lda)];
        }
    } else {
        if (row >= col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
        if (row < col && (col - row) <= k) {
            return a[(col - row) + (row * lda)];
        }
    }

    return SBMVB_REAL_LITERAL(0.0);
}

static void assert_vector_close_real(const SBMVB_REAL_TYPE *actual, const SBMVB_REAL_TYPE *expected, int n, int incy,
                                     SBMVB_REAL_TYPE tol, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        SBMVB_REAL_ASSERT_EQ(actual[y_start + (i * incy)], expected[y_start + (i * incy)], tol, label);
    }
}

static void assert_vector_ieee_equal_real(const SBMVB_REAL_TYPE *actual, const SBMVB_REAL_TYPE *expected, int n,
                                          int incy, const char *prefix) {
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int i = 0; i < n; ++i) {
        char label[96];
        snprintf(label, sizeof(label), "%s y[%d]", prefix, i);
        SBMVB_REAL_ASSERT_IEEE_EQ(actual[y_start + (i * incy)], expected[y_start + (i * incy)], label);
    }
}

static void apply_sbmv_expected_real(char uplo, int n, int k, SBMVB_REAL_TYPE alpha, const SBMVB_REAL_TYPE *a, int lda,
                                     const SBMVB_REAL_TYPE *x, int incx, SBMVB_REAL_TYPE beta, SBMVB_REAL_TYPE *y,
                                     int incy) {
    int upper = (uplo == 'U' || uplo == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;
    int y_start = (incy > 0) ? 0 : (1 - n) * incy;

    for (int row = 0; row < n; ++row) {
        SBMVB_REAL_TYPE sum = SBMVB_REAL_LITERAL(0.0);
        int y_index = y_start + (row * incy);

        for (int col = 0; col < n; ++col) {
            sum += symmetric_banded_entry_real(a, lda, k, upper, row, col) * x[x_start + (col * incx)];
        }

        y[y_index] = (alpha * sum) + (beta * y[y_index]);
    }
}

static void test_upper_matches_expected(void) {
    TEST_SUITE(SBMVB_REAL_SUITE_NAME);
    TEST_CASE(SBMVB_REAL_LABEL ": upper symmetric banded multiply matches explicit expansion");
    {
        SBMVB_REAL_TYPE a[6] = {SBMVB_REAL_LITERAL(0.0), SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(0.5),
                                SBMVB_REAL_LITERAL(3.0), SBMVB_REAL_LITERAL(4.0), SBMVB_REAL_LITERAL(5.0)};
        SBMVB_REAL_TYPE x[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(-2.0), SBMVB_REAL_LITERAL(0.75)};
        SBMVB_REAL_TYPE y[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(0.5), SBMVB_REAL_LITERAL(-1.5)};
        SBMVB_REAL_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_real('U', 3, 1, SBMVB_REAL_LITERAL(1.5), a, 2, x, 1, SBMVB_REAL_LITERAL(-0.25), expected,
                                 1);

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, SBMVB_REAL_LITERAL(1.5), a, 2, x, 1,
                         SBMVB_REAL_LITERAL(-0.25), y, 1);
        assert_vector_close_real(y, expected, 3, 1, SBMVB_REAL_TOL, "upper");
    }
}

static void test_lower_negative_strides(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": lower symmetric banded multiply supports negative strides");
    {
        SBMVB_REAL_TYPE a[6] = {SBMVB_REAL_LITERAL(2.0),  SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(3.0),
                                SBMVB_REAL_LITERAL(-1.5), SBMVB_REAL_LITERAL(6.0), SBMVB_REAL_LITERAL(0.0)};
        SBMVB_REAL_TYPE x[3] = {SBMVB_REAL_LITERAL(3.0), SBMVB_REAL_LITERAL(-2.0), SBMVB_REAL_LITERAL(1.0)};
        SBMVB_REAL_TYPE y[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(-3.0), SBMVB_REAL_LITERAL(2.0)};
        SBMVB_REAL_TYPE expected[3];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_real('L', 3, 1, SBMVB_REAL_LITERAL(-0.5), a, 2, x, -1, SBMVB_REAL_LITERAL(0.75), expected,
                                 -1);

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, SBMVB_REAL_LITERAL(-0.5), a, 2, x, -1,
                         SBMVB_REAL_LITERAL(0.75), y, -1);
        assert_vector_close_real(y, expected, 3, -1, SBMVB_REAL_TOL, "lower neg stride");
    }
}

static void test_zero_alpha_scales_y_only(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": zero alpha leaves only beta-scaled y");
    {
        SBMVB_REAL_TYPE a[3] = {SBMVB_REAL_LITERAL(2.0), SBMVB_REAL_LITERAL(0.0), SBMVB_REAL_LITERAL(3.0)};
        SBMVB_REAL_TYPE x[2] = {SBMVB_REAL_LITERAL(2.0), SBMVB_REAL_LITERAL(-1.0)};
        SBMVB_REAL_TYPE y[2] = {SBMVB_REAL_LITERAL(-0.5), SBMVB_REAL_LITERAL(1.5)};
        SBMVB_REAL_TYPE expected[2];

        memcpy(expected, y, sizeof(y));
        apply_sbmv_expected_real('U', 2, 0, SBMVB_REAL_LITERAL(0.0), a, 2, x, 1, SBMVB_REAL_LITERAL(-0.5), expected, 1);

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_UPPER, 2, 0, SBMVB_REAL_LITERAL(0.0), a, 2, x, 1,
                         SBMVB_REAL_LITERAL(-0.5), y, 1);
        assert_vector_close_real(y, expected, 2, 1, SBMVB_REAL_TOL, "zero alpha");
    }
}

static void test_row_major_flips_uplo(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": row-major matches flipped-uplo column-major path");
    {
        SBMVB_REAL_TYPE a_lower[6] = {SBMVB_REAL_LITERAL(2.0),  SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(4.0),
                                      SBMVB_REAL_LITERAL(-1.0), SBMVB_REAL_LITERAL(5.0), SBMVB_REAL_LITERAL(0.0)};
        SBMVB_REAL_TYPE x[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(-2.0), SBMVB_REAL_LITERAL(0.75)};
        SBMVB_REAL_TYPE y_col[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(2.0), SBMVB_REAL_LITERAL(-3.0)};
        SBMVB_REAL_TYPE y_row[3];

        memcpy(y_row, y_col, sizeof(y_col));
        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_LOWER, 3, 1, SBMVB_REAL_LITERAL(1.0), a_lower, 2, x, 1,
                         SBMVB_REAL_LITERAL(0.0), y_col, 1);
        SBMVB_REAL_CBLAS(CBLAS_ROW_MAJOR, CBLAS_UPPER, 3, 1, SBMVB_REAL_LITERAL(1.0), a_lower, 2, x, 1,
                         SBMVB_REAL_LITERAL(0.0), y_row, 1);
        assert_vector_close_real(y_row, y_col, 3, 1, SBMVB_REAL_TOL, "row-major flip");
    }
}

static void test_zero_dimension_leaves_y_unchanged(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": zero-dimension quick return leaves y unchanged");
    {
        SBMVB_REAL_TYPE a[1] = {INFINITY};
        SBMVB_REAL_TYPE x[1] = {NAN};
        SBMVB_REAL_TYPE y[2] = {NAN, SBMVB_REAL_LITERAL(-0.0)};
        SBMVB_REAL_TYPE expected[2] = {NAN, SBMVB_REAL_LITERAL(-0.0)};

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_UPPER, 0, 0, SBMVB_REAL_LITERAL(2.0), a, 1, x, 1,
                         SBMVB_REAL_LITERAL(-1.0), y, 1);
        assert_vector_ieee_equal_real(y, expected, 2, 1, "zero-dimension");
    }
}

static void test_zero_alpha_and_unit_beta_leave_y_unchanged(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": alpha zero and beta one leaves y unchanged");
    {
        SBMVB_REAL_TYPE a[4] = {SBMVB_REAL_LITERAL(2.0), SBMVB_REAL_LITERAL(0.0), SBMVB_REAL_LITERAL(-3.0),
                                SBMVB_REAL_LITERAL(4.0)};
        SBMVB_REAL_TYPE x[3] = {SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(-2.0), SBMVB_REAL_LITERAL(3.0)};
        SBMVB_REAL_TYPE y[3] = {SBMVB_REAL_LITERAL(0.5), SBMVB_REAL_LITERAL(-1.5), SBMVB_REAL_LITERAL(2.5)};
        SBMVB_REAL_TYPE expected[3];

        memcpy(expected, y, sizeof(y));

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_UPPER, 3, 1, SBMVB_REAL_LITERAL(0.0), a, 2, x, 1,
                         SBMVB_REAL_LITERAL(1.0), y, 1);
        assert_vector_close_real(y, expected, 3, 1, SBMVB_REAL_TOL, "alpha-zero-beta-one");
    }
}

static void test_offset_windows_match_expected(void) {
    TEST_CASE(SBMVB_REAL_LABEL ": offset x/y and embedded band window match expected result");
    {
        int n = 2;
        int k = 1;
        int lda = 3;
        int incx = 2;
        int incy = 2;
        SBMVB_REAL_TYPE alpha = SBMVB_REAL_LITERAL(-1.25);
        SBMVB_REAL_TYPE beta = SBMVB_REAL_LITERAL(0.25);
        SBMVB_REAL_TYPE a_storage[8] = {SBMVB_REAL_LITERAL(50.0), SBMVB_REAL_LITERAL(0.0),  SBMVB_REAL_LITERAL(0.0),
                                        SBMVB_REAL_LITERAL(4.0),  SBMVB_REAL_LITERAL(51.0), SBMVB_REAL_LITERAL(1.0),
                                        SBMVB_REAL_LITERAL(3.0),  SBMVB_REAL_LITERAL(52.0)};
        SBMVB_REAL_TYPE x_storage[5] = {SBMVB_REAL_LITERAL(-9.0), SBMVB_REAL_LITERAL(2.0), SBMVB_REAL_LITERAL(8.0),
                                        SBMVB_REAL_LITERAL(-1.5), SBMVB_REAL_LITERAL(7.0)};
        SBMVB_REAL_TYPE y_storage[5] = {SBMVB_REAL_LITERAL(-7.0), SBMVB_REAL_LITERAL(1.0), SBMVB_REAL_LITERAL(5.0),
                                        SBMVB_REAL_LITERAL(-2.0), SBMVB_REAL_LITERAL(4.0)};
        SBMVB_REAL_TYPE expected_storage[5];

        memcpy(expected_storage, y_storage, sizeof(y_storage));
        apply_sbmv_expected_real('U', n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta, &expected_storage[1],
                                 incy);

        SBMVB_REAL_CBLAS(CBLAS_COL_MAJOR, CBLAS_UPPER, n, k, alpha, &a_storage[1], lda, &x_storage[1], incx, beta,
                         &y_storage[1], incy);

        assert_vector_close_real(&y_storage[1], &expected_storage[1], n, incy, SBMVB_REAL_TOL, "offset window");
        SBMVB_REAL_ASSERT_EQ(a_storage[0], SBMVB_REAL_LITERAL(50.0), SBMVB_REAL_TOL, "a guard before");
        SBMVB_REAL_ASSERT_EQ(a_storage[7], SBMVB_REAL_LITERAL(52.0), SBMVB_REAL_TOL, "a guard after");
        SBMVB_REAL_ASSERT_EQ(x_storage[0], SBMVB_REAL_LITERAL(-9.0), SBMVB_REAL_TOL, "x guard before");
        SBMVB_REAL_ASSERT_EQ(x_storage[4], SBMVB_REAL_LITERAL(7.0), SBMVB_REAL_TOL, "x guard after");
        SBMVB_REAL_ASSERT_EQ(y_storage[0], SBMVB_REAL_LITERAL(-7.0), SBMVB_REAL_TOL, "y guard before");
        SBMVB_REAL_ASSERT_EQ(y_storage[4], SBMVB_REAL_LITERAL(4.0), SBMVB_REAL_TOL, "y guard after");
    }
}

int main(void) {
    srand(42);
    test_upper_matches_expected();
    test_lower_negative_strides();
    test_zero_alpha_scales_y_only();
    test_row_major_flips_uplo();
    test_zero_dimension_leaves_y_unchanged();
    test_zero_alpha_and_unit_beta_leave_y_unchanged();
    test_offset_windows_match_expected();
    print_test_summary(SBMVB_REAL_SUMMARY_NAME);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef SBMVB_REAL_TYPE
#undef SBMVB_REAL_LITERAL
#undef SBMVB_REAL_ASSERT_EQ
#undef SBMVB_REAL_TOL
#undef SBMVB_REAL_CBLAS
#undef SBMVB_REAL_SUITE_NAME
#undef SBMVB_REAL_SUMMARY_NAME
#undef SBMVB_REAL_LABEL

#endif
/* TESTS_BLAS_L2_SBMV_REAL_TEST_TEMPLATE_H */
