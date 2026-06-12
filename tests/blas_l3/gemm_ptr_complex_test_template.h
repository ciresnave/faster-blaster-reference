#ifndef GEMM_PTR_FN
#error GEMM_PTR_FN must be defined before including this template.
#endif

#ifndef GEMM_DIRECT_FN
#error GEMM_DIRECT_FN must be defined before including this template.
#endif

#ifndef GEMM_PTR_LABEL
#error GEMM_PTR_LABEL must be defined before including this template.
#endif

#ifndef GEMM_PTR_COMPLEX_TYPE
#error GEMM_PTR_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef GEMM_PTR_MAKE
#error GEMM_PTR_MAKE must be defined before including this template.
#endif

#ifndef GEMM_PTR_REAL_PART
#error GEMM_PTR_REAL_PART must be defined before including this template.
#endif

#ifndef GEMM_PTR_IMAG_PART
#error GEMM_PTR_IMAG_PART must be defined before including this template.
#endif

#ifndef GEMM_PTR_ASSERT_PART
#error GEMM_PTR_ASSERT_PART must be defined before including this template.
#endif

#ifndef GEMM_PTR_ASSERT_COMPLEX_IEEE_EQ
#error GEMM_PTR_ASSERT_COMPLEX_IEEE_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <string.h>

#define GEMM_PTR_COMPARE_COMPLEX_IEEE(actual, expected, length)                                                        \
    _Generic(*(actual),                                                                                                \
        float _Complex: compare_complex_float_array_ieee,                                                              \
        double _Complex: compare_complex_double_array_ieee)(                                                           \
        (actual), (expected), (length), _Generic(*(actual), float _Complex: 1.0e-5F, double _Complex: 1.0e-12))

typedef void (*gemm_ptr_fn_t)(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                              const GEMM_PTR_COMPLEX_TYPE *a, const int *lda, const GEMM_PTR_COMPLEX_TYPE *b,
                              const int *ldb, const GEMM_PTR_COMPLEX_TYPE *beta, GEMM_PTR_COMPLEX_TYPE *c,
                              const int *ldc);

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static GEMM_PTR_COMPLEX_TYPE conjugate_value(GEMM_PTR_COMPLEX_TYPE value) {
    return GEMM_PTR_MAKE(GEMM_PTR_REAL_PART(value), -GEMM_PTR_IMAG_PART(value));
}

static GEMM_PTR_COMPLEX_TYPE gemm_entry(const GEMM_PTR_COMPLEX_TYPE *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_value(matrix[col + (row * ld)]);
}

static void expected_gemm_compute(char transa, char transb, int m, int n, int k, const GEMM_PTR_COMPLEX_TYPE *a,
                                  int lda, const GEMM_PTR_COMPLEX_TYPE *b, int ldb, const GEMM_PTR_COMPLEX_TYPE *beta,
                                  const GEMM_PTR_COMPLEX_TYPE *c_in, int ldc, GEMM_PTR_COMPLEX_TYPE *expected) {
    const GEMM_PTR_COMPLEX_TYPE beta_value = beta ? *beta : GEMM_PTR_MAKE(0.0, 0.0);

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            GEMM_PTR_COMPLEX_TYPE value =
                beta ? (beta_value * c_in[matrix_index(ldc, row, col)]) : GEMM_PTR_MAKE(0.0, 0.0);

            for (int depth = 0; depth < k; ++depth) {
                value += gemm_entry(a, lda, transa, row, depth) * gemm_entry(b, ldb, transb, depth, col);
            }

            expected[matrix_index(ldc, row, col)] = value;
        }
    }
}

static void test_non_null_pointer_is_callable(void) {
    TEST_SUITE(GEMM_PTR_LABEL " basic");
    TEST_CASE(GEMM_PTR_LABEL ": non-null returned pointer is callable");
    {
        gemm_ptr_fn_t function = (gemm_ptr_fn_t)GEMM_PTR_FN();

        ASSERT_TRUE(function != NULL, "returned pointer is non-null");
    }
}

static void test_pointer_call_n_zero_quick_return(void) {
    TEST_CASE(GEMM_PTR_LABEL ": pointer call n=0 quick return leaves output unchanged");
    {
        gemm_ptr_fn_t function = (gemm_ptr_fn_t)GEMM_PTR_FN();
        const char trans = 'N';
        const int m = 2;
        const int n = 0;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const GEMM_PTR_COMPLEX_TYPE beta = GEMM_PTR_MAKE(-0.5, 0.25);
        GEMM_PTR_COMPLEX_TYPE a[4] = {GEMM_PTR_MAKE(1.0, 0.5), GEMM_PTR_MAKE(-2.0, 1.0), GEMM_PTR_MAKE(0.5, -1.5),
                                      GEMM_PTR_MAKE(3.0, 0.25)};
        GEMM_PTR_COMPLEX_TYPE b[4] = {GEMM_PTR_MAKE(0.25, -0.5), GEMM_PTR_MAKE(1.0, 1.25), GEMM_PTR_MAKE(-1.5, 0.75),
                                      GEMM_PTR_MAKE(2.0, -0.25)};
        GEMM_PTR_COMPLEX_TYPE c[4] = {GEMM_PTR_MAKE(NAN, -0.0), GEMM_PTR_MAKE(INFINITY, -INFINITY),
                                      GEMM_PTR_MAKE(-INFINITY, NAN), GEMM_PTR_MAKE(0.0, -0.0)};
        GEMM_PTR_COMPLEX_TYPE expected[4] = {GEMM_PTR_MAKE(NAN, -0.0), GEMM_PTR_MAKE(INFINITY, -INFINITY),
                                             GEMM_PTR_MAKE(-INFINITY, NAN), GEMM_PTR_MAKE(0.0, -0.0)};

        function(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(c, expected, 4), "n zero");
    }
}

static void test_pointer_call_k_zero_scales_output_by_beta(void) {
    TEST_CASE(GEMM_PTR_LABEL ": pointer call k=0 scales output by beta");
    {
        gemm_ptr_fn_t function = (gemm_ptr_fn_t)GEMM_PTR_FN();
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 0;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 2;
        const GEMM_PTR_COMPLEX_TYPE beta = GEMM_PTR_MAKE(-0.5, 0.25);
        GEMM_PTR_COMPLEX_TYPE a[1] = {GEMM_PTR_MAKE(1.0, 0.5)};
        GEMM_PTR_COMPLEX_TYPE b[1] = {GEMM_PTR_MAKE(2.0, -1.0)};
        GEMM_PTR_COMPLEX_TYPE c[4] = {GEMM_PTR_MAKE(NAN, -0.0), GEMM_PTR_MAKE(INFINITY, -INFINITY),
                                      GEMM_PTR_MAKE(-INFINITY, NAN), GEMM_PTR_MAKE(0.0, -0.0)};
        GEMM_PTR_COMPLEX_TYPE expected[4];

        expected_gemm_compute(trans, trans, m, n, k, a, lda, b, ldb, &beta, c, ldc, expected);
        function(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(c, expected, 4), "k zero beta scale");
    }
}

static void test_pointer_call_invalid_ldc_leaves_output_unchanged(void) {
    TEST_CASE(GEMM_PTR_LABEL ": pointer call invalid ldc leaves output unchanged");
    {
        gemm_ptr_fn_t function = (gemm_ptr_fn_t)GEMM_PTR_FN();
        const char trans = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 0;
        const GEMM_PTR_COMPLEX_TYPE beta = GEMM_PTR_MAKE(-0.5, 0.25);
        GEMM_PTR_COMPLEX_TYPE a[4] = {GEMM_PTR_MAKE(1.0, 0.5), GEMM_PTR_MAKE(-2.0, 1.0), GEMM_PTR_MAKE(0.5, -1.5),
                                      GEMM_PTR_MAKE(3.0, 0.25)};
        GEMM_PTR_COMPLEX_TYPE b[4] = {GEMM_PTR_MAKE(0.25, -0.5), GEMM_PTR_MAKE(1.0, 1.25), GEMM_PTR_MAKE(-1.5, 0.75),
                                      GEMM_PTR_MAKE(2.0, -0.25)};
        GEMM_PTR_COMPLEX_TYPE c[4] = {GEMM_PTR_MAKE(NAN, -0.0), GEMM_PTR_MAKE(INFINITY, -INFINITY),
                                      GEMM_PTR_MAKE(-INFINITY, NAN), GEMM_PTR_MAKE(0.0, -0.0)};
        GEMM_PTR_COMPLEX_TYPE expected[4] = {GEMM_PTR_MAKE(NAN, -0.0), GEMM_PTR_MAKE(INFINITY, -INFINITY),
                                             GEMM_PTR_MAKE(-INFINITY, NAN), GEMM_PTR_MAKE(0.0, -0.0)};

        function(&trans, &trans, &m, &n, &k, a, &lda, b, &ldb, &beta, c, &ldc);
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(c, expected, 4), "invalid ldc");
    }
}

static void test_pointer_call_null_beta_conjugate_transpose_with_padded_ldc_preserves_nan_guards(void) {
    TEST_CASE(GEMM_PTR_LABEL ": pointer call null beta conjugate-transpose with padded ldc preserves NAN guards");
    {
        gemm_ptr_fn_t function = (gemm_ptr_fn_t)GEMM_PTR_FN();
        const char transa = 'C';
        const char transb = 'N';
        const int m = 2;
        const int n = 2;
        const int k = 2;
        const int lda = 2;
        const int ldb = 2;
        const int ldc = 3;
        GEMM_PTR_COMPLEX_TYPE a[4] = {GEMM_PTR_MAKE(1.0, 2.0), GEMM_PTR_MAKE(-2.0, 0.5), GEMM_PTR_MAKE(0.5, -1.5),
                                      GEMM_PTR_MAKE(3.0, 0.25)};
        GEMM_PTR_COMPLEX_TYPE b[4] = {GEMM_PTR_MAKE(0.25, -1.5), GEMM_PTR_MAKE(2.0, 0.5), GEMM_PTR_MAKE(1.0, -0.25),
                                      GEMM_PTR_MAKE(-0.5, 1.0)};
        GEMM_PTR_COMPLEX_TYPE c[6] = {GEMM_PTR_MAKE(0.5, -1.0),      GEMM_PTR_MAKE(1.5, 0.25),
                                      GEMM_PTR_MAKE(NAN, -INFINITY), GEMM_PTR_MAKE(2.0, -0.5),
                                      GEMM_PTR_MAKE(-0.25, 0.75),    GEMM_PTR_MAKE(INFINITY, NAN)};
        GEMM_PTR_COMPLEX_TYPE expected[6];
        GEMM_PTR_COMPLEX_TYPE a_expected[4];
        GEMM_PTR_COMPLEX_TYPE b_expected[4];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_compute(transa, transb, m, n, k, a, lda, b, ldb, NULL, c, ldc, expected);
        function(&transa, &transb, &m, &n, &k, a, &lda, b, &ldb, NULL, c, &ldc);
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(a, a_expected, 4), "A unchanged");
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(b, b_expected, 4), "B unchanged");
        ASSERT_TRUE(GEMM_PTR_COMPARE_COMPLEX_IEEE(c, expected, 6), "null beta conjugate padded ldc");
    }
}

int main(void) {
    srand(42);
    test_non_null_pointer_is_callable();
    test_pointer_call_n_zero_quick_return();
    test_pointer_call_k_zero_scales_output_by_beta();
    test_pointer_call_invalid_ldc_leaves_output_unchanged();
    test_pointer_call_null_beta_conjugate_transpose_with_padded_ldc_preserves_nan_guards();
    print_test_summary(GEMM_PTR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
