#ifndef CBLAS_GEMM_PACK_GET_SIZE_FN
#error CBLAS_GEMM_PACK_GET_SIZE_FN must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_GET_SIZE_LABEL
#error CBLAS_GEMM_PACK_GET_SIZE_LABEL must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE
#error CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE must be defined before including this template.
#endif

#include "../test_common.h"

static void test_identifier_zero_defaults_to_a_dimensions(void) {
    TEST_SUITE(CBLAS_GEMM_PACK_GET_SIZE_LABEL " basic");
    TEST_CASE(CBLAS_GEMM_PACK_GET_SIZE_LABEL ": identifier zero defaults to A dimensions");
    {
        int m = 2;
        int n = 5;
        int k = 3;
        int actual = CBLAS_GEMM_PACK_GET_SIZE_FN(0, m, n, k);
        int expected = m * k * CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE;

        ASSERT_EQ_INT(actual, expected, "identifier zero uses A dimensions");
    }
}

static void test_identifier_b_is_row_major_transpose_agnostic(void) {
    TEST_CASE(CBLAS_GEMM_PACK_GET_SIZE_LABEL
              ": identifier B is row-major/transpose agnostic and uses k-by-n dimensions");
    {
        int m = 2;
        int n = 5;
        int k = 3;
        int actual = CBLAS_GEMM_PACK_GET_SIZE_FN('b', m, n, k);
        int expected = k * n * CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE;

        ASSERT_EQ_INT(actual, expected, "identifier B uses k*n dimensions");
    }
}

static void test_unknown_nonzero_identifier_defaults_to_b_dimensions(void) {
    TEST_CASE(CBLAS_GEMM_PACK_GET_SIZE_LABEL ": unknown nonzero identifier defaults to B dimensions");
    {
        int m = 4;
        int n = 3;
        int k = 2;
        int actual = CBLAS_GEMM_PACK_GET_SIZE_FN('?', m, n, k);
        int expected = k * n * CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE;

        ASSERT_EQ_INT(actual, expected, "unknown identifier uses B dimensions");
    }
}

static void test_invalid_nonpositive_dimensions_return_zero(void) {
    TEST_CASE(CBLAS_GEMM_PACK_GET_SIZE_LABEL ": invalid nonpositive dimensions return zero");
    {
        int actual = CBLAS_GEMM_PACK_GET_SIZE_FN('A', 2, 0, 3);

        ASSERT_EQ_INT(actual, 0, "nonpositive dimensions return zero");
    }
}

int main(void) {
    srand(42);
    test_identifier_zero_defaults_to_a_dimensions();
    test_identifier_b_is_row_major_transpose_agnostic();
    test_unknown_nonzero_identifier_defaults_to_b_dimensions();
    test_invalid_nonpositive_dimensions_return_zero();
    print_test_summary(CBLAS_GEMM_PACK_GET_SIZE_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
