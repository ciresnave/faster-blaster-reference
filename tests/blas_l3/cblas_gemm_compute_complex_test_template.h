#ifndef CBLAS_GEMM_COMPUTE_FN
#error CBLAS_GEMM_COMPUTE_FN must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_LABEL
#error CBLAS_GEMM_COMPUTE_LABEL must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_COMPLEX_TYPE
#error CBLAS_GEMM_COMPUTE_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_MAKE
#error CBLAS_GEMM_COMPUTE_MAKE must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_REAL_PART
#error CBLAS_GEMM_COMPUTE_REAL_PART must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_IMAG_PART
#error CBLAS_GEMM_COMPUTE_IMAG_PART must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_COMPUTE_ASSERT_PART
#error CBLAS_GEMM_COMPUTE_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <string.h>

#define CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(actual, expected, length)                                              \
    _Generic(*(actual),                                                                                                \
        float _Complex: compare_complex_float_array_ieee,                                                              \
        double _Complex: compare_complex_double_array_ieee)(                                                           \
        (actual), (expected), (length), _Generic(*(actual), float _Complex: 1.0e-5F, double _Complex: 1.0e-12))

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static char cblas_trans_to_char(int value) {
    if (value == 112) {
        return 'T';
    }
    if (value == 113) {
        return 'C';
    }
    if (value == 114) {
        return 'P';
    }
    return 'N';
}

static CBLAS_GEMM_COMPUTE_COMPLEX_TYPE conjugate_value(CBLAS_GEMM_COMPUTE_COMPLEX_TYPE value) {
    return CBLAS_GEMM_COMPUTE_MAKE(CBLAS_GEMM_COMPUTE_REAL_PART(value), -CBLAS_GEMM_COMPUTE_IMAG_PART(value));
}

static CBLAS_GEMM_COMPUTE_COMPLEX_TYPE gemm_entry(const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE *matrix, int ld, char trans,
                                                  int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_value(matrix[col + (row * ld)]);
}

static void expected_gemm_compute(int transa, int transb, int m, int n, int k, const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE *a,
                                  int lda, const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE *b, int ldb,
                                  CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta, const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE *c_in,
                                  int ldc, CBLAS_GEMM_COMPUTE_COMPLEX_TYPE *expected) {
    const char ta = cblas_trans_to_char(transa);
    const char tb = cblas_trans_to_char(transb);

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            CBLAS_GEMM_COMPUTE_COMPLEX_TYPE value = beta * c_in[matrix_index(ldc, row, col)];

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry(a, lda, ta, row, depth) * gemm_entry(b, ldb, tb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_n_zero_quick_return_leaves_output_unchanged(void) {
    TEST_SUITE(CBLAS_GEMM_COMPUTE_LABEL " basic");
    TEST_CASE(CBLAS_GEMM_COMPUTE_LABEL ": n=0 quick return leaves output unchanged");
    {
        const int order = 101;
        const int trans = 111;
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta = CBLAS_GEMM_COMPUTE_MAKE(-0.5, 0.25);
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a[4] = {CBLAS_GEMM_COMPUTE_MAKE(1.0, 0.5), CBLAS_GEMM_COMPUTE_MAKE(-2.0, 1.0),
                                                CBLAS_GEMM_COMPUTE_MAKE(0.5, -1.5), CBLAS_GEMM_COMPUTE_MAKE(3.0, 0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b[4] = {CBLAS_GEMM_COMPUTE_MAKE(0.25, -0.5), CBLAS_GEMM_COMPUTE_MAKE(1.0, 1.25),
                                                CBLAS_GEMM_COMPUTE_MAKE(-1.5, 0.75),
                                                CBLAS_GEMM_COMPUTE_MAKE(2.0, -0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -0.0), CBLAS_GEMM_COMPUTE_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_COMPUTE_MAKE(-INFINITY, NAN), CBLAS_GEMM_COMPUTE_MAKE(0.0, -0.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE expected[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -0.0), CBLAS_GEMM_COMPUTE_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_COMPUTE_MAKE(-INFINITY, NAN), CBLAS_GEMM_COMPUTE_MAKE(0.0, -0.0)};

        CBLAS_GEMM_COMPUTE_FN(order, trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc);
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(c, expected, 4), "n zero");
    }
}

static void test_k_zero_scales_output_by_beta(void) {
    TEST_CASE(CBLAS_GEMM_COMPUTE_LABEL ": k=0 scales output by beta");
    {
        const int order = 101;
        const int trans = 111;
        const int m = 2;
        const int n = 2;
        const int k = 0;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta = CBLAS_GEMM_COMPUTE_MAKE(-0.5, 0.25);
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a[1] = {CBLAS_GEMM_COMPUTE_MAKE(1.0, 0.5)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b[1] = {CBLAS_GEMM_COMPUTE_MAKE(2.0, -1.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -0.0), CBLAS_GEMM_COMPUTE_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_COMPUTE_MAKE(-INFINITY, NAN), CBLAS_GEMM_COMPUTE_MAKE(0.0, -0.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE expected[4];

        expected_gemm_compute(trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc, expected);
        CBLAS_GEMM_COMPUTE_FN(order, trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc);
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(c, expected, 4), "k zero beta scale");
    }
}

static void test_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE(CBLAS_GEMM_COMPUTE_LABEL ": invalid ldc leaves output unchanged");
    {
        const int order = 101;
        const int trans = 111;
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 0;
        const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta = CBLAS_GEMM_COMPUTE_MAKE(-0.5, 0.25);
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a[4] = {CBLAS_GEMM_COMPUTE_MAKE(1.0, 0.5), CBLAS_GEMM_COMPUTE_MAKE(-2.0, 1.0),
                                                CBLAS_GEMM_COMPUTE_MAKE(0.5, -1.5), CBLAS_GEMM_COMPUTE_MAKE(3.0, 0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b[4] = {CBLAS_GEMM_COMPUTE_MAKE(0.25, -0.5), CBLAS_GEMM_COMPUTE_MAKE(1.0, 1.25),
                                                CBLAS_GEMM_COMPUTE_MAKE(-1.5, 0.75),
                                                CBLAS_GEMM_COMPUTE_MAKE(2.0, -0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -0.0), CBLAS_GEMM_COMPUTE_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_COMPUTE_MAKE(-INFINITY, NAN), CBLAS_GEMM_COMPUTE_MAKE(0.0, -0.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE expected[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -0.0), CBLAS_GEMM_COMPUTE_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_COMPUTE_MAKE(-INFINITY, NAN), CBLAS_GEMM_COMPUTE_MAKE(0.0, -0.0)};

        CBLAS_GEMM_COMPUTE_FN(order, trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc);
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(c, expected, 4), "invalid ldc");
    }
}

static void test_invalid_order_ignored_and_conjugate_transpose_matches_formula(void) {
    TEST_CASE(CBLAS_GEMM_COMPUTE_LABEL ": invalid order ignored and conjugate-transpose matches formula");
    {
        const int order = -1;
        const int transa = 113;
        const int transb = 111;
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta = CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0);
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a[4] = {CBLAS_GEMM_COMPUTE_MAKE(1.0, 2.0), CBLAS_GEMM_COMPUTE_MAKE(-2.0, 0.5),
                                                CBLAS_GEMM_COMPUTE_MAKE(0.5, -1.5), CBLAS_GEMM_COMPUTE_MAKE(3.0, 0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b[4] = {CBLAS_GEMM_COMPUTE_MAKE(0.25, -1.5), CBLAS_GEMM_COMPUTE_MAKE(2.0, 0.5),
                                                CBLAS_GEMM_COMPUTE_MAKE(1.0, -0.25),
                                                CBLAS_GEMM_COMPUTE_MAKE(-0.5, 1.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c[4] = {CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0), CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0),
                                                CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0), CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c_zero[4] = {
            CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0), CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0), CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0),
            CBLAS_GEMM_COMPUTE_MAKE(0.0, 0.0)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE expected[4];

        expected_gemm_compute(transa, transb, m, n, k, a, lda, b, ldb, beta, c_zero, ldc, expected);
        CBLAS_GEMM_COMPUTE_FN(order, transa, transb, m, n, k, a, lda, b, ldb, beta, c, ldc);
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(c, expected, 4), "invalid order conjugate");
    }
}

static void test_row_major_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE(CBLAS_GEMM_COMPUTE_LABEL ": row-major padded ldc preserves NAN guards");
    {
        const int order = 102;
        const int trans = 111;
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        const CBLAS_GEMM_COMPUTE_COMPLEX_TYPE beta = CBLAS_GEMM_COMPUTE_MAKE(-0.25, 0.5);
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a[4] = {CBLAS_GEMM_COMPUTE_MAKE(1.0, 0.5), CBLAS_GEMM_COMPUTE_MAKE(-2.0, 1.0),
                                                CBLAS_GEMM_COMPUTE_MAKE(0.5, -1.5), CBLAS_GEMM_COMPUTE_MAKE(3.0, 0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b[4] = {CBLAS_GEMM_COMPUTE_MAKE(0.25, -0.5), CBLAS_GEMM_COMPUTE_MAKE(1.0, 1.25),
                                                CBLAS_GEMM_COMPUTE_MAKE(-1.5, 0.75),
                                                CBLAS_GEMM_COMPUTE_MAKE(2.0, -0.25)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE c[6] = {
            CBLAS_GEMM_COMPUTE_MAKE(0.5, -1.0),      CBLAS_GEMM_COMPUTE_MAKE(1.5, 0.25),
            CBLAS_GEMM_COMPUTE_MAKE(NAN, -INFINITY), CBLAS_GEMM_COMPUTE_MAKE(2.0, -0.5),
            CBLAS_GEMM_COMPUTE_MAKE(-0.25, 0.75),    CBLAS_GEMM_COMPUTE_MAKE(INFINITY, NAN)};
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE expected[6];
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE a_expected[4];
        CBLAS_GEMM_COMPUTE_COMPLEX_TYPE b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute(trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc, expected);
        CBLAS_GEMM_COMPUTE_FN(order, trans, trans, m, n, k, a, lda, b, ldb, beta, c, ldc);
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(a, a_expected, 4), "A unchanged");
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(b, b_expected, 4), "B unchanged");
        ASSERT_TRUE(CBLAS_GEMM_COMPUTE_COMPARE_COMPLEX_IEEE(c, expected, 6), "row-major padded ldc");
    }
}

int main(void) {
    srand(42);
    test_n_zero_quick_return_leaves_output_unchanged();
    test_k_zero_scales_output_by_beta();
    test_invalid_ldc_leaves_output_unchanged();
    test_invalid_order_ignored_and_conjugate_transpose_matches_formula();
    test_row_major_padded_ldc_preserves_nan_guards();
    print_test_summary(CBLAS_GEMM_COMPUTE_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
