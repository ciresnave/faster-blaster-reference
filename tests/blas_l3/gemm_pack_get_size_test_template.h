#ifndef GEMM_PACK_GET_SIZE_FN
#error GEMM_PACK_GET_SIZE_FN must be defined before including this template.
#endif

#ifndef GEMM_PACK_GET_SIZE_LABEL
#error GEMM_PACK_GET_SIZE_LABEL must be defined before including this template.
#endif

#ifndef GEMM_PACK_GET_SIZE_ELEM_SIZE
#error GEMM_PACK_GET_SIZE_ELEM_SIZE must be defined before including this template.
#endif

#include "../test_common.h"

static void test_null_identifier_defaults_to_a_dimensions(void) {
    TEST_SUITE(GEMM_PACK_GET_SIZE_LABEL " basic");
    TEST_CASE(GEMM_PACK_GET_SIZE_LABEL ": null identifier defaults to A dimensions");
    {
        int m = 2;
        int n = 5;
        int k = 3;
        int actual = GEMM_PACK_GET_SIZE_FN(NULL, &m, &n, &k);
        int expected = m * k * GEMM_PACK_GET_SIZE_ELEM_SIZE;

        ASSERT_EQ_INT(actual, expected, "null identifier uses A dimensions");
    }
}

static void test_identifier_b_uses_k_by_n_dimensions(void) {
    TEST_CASE(GEMM_PACK_GET_SIZE_LABEL ": identifier B is row-major/transpose agnostic and uses k-by-n dimensions");
    {
        char identifier = 'b';
        int m = 2;
        int n = 5;
        int k = 3;
        int actual = GEMM_PACK_GET_SIZE_FN(&identifier, &m, &n, &k);
        int expected = k * n * GEMM_PACK_GET_SIZE_ELEM_SIZE;

        ASSERT_EQ_INT(actual, expected, "identifier B uses k*n dimensions");
    }
}

static void test_nonpositive_or_null_dimension_returns_zero(void) {
    TEST_CASE(GEMM_PACK_GET_SIZE_LABEL ": nonpositive or null dimension returns zero");
    {
        char identifier = 'A';
        int m = 2;
        int k = 3;
        int actual = GEMM_PACK_GET_SIZE_FN(&identifier, &m, NULL, &k);

        ASSERT_EQ_INT(actual, 0, "null dimension pointer returns zero");
    }
}

int main(void) {
    srand(42);
    test_null_identifier_defaults_to_a_dimensions();
    test_identifier_b_uses_k_by_n_dimensions();
    test_nonpositive_or_null_dimension_returns_zero();
    print_test_summary(GEMM_PACK_GET_SIZE_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
