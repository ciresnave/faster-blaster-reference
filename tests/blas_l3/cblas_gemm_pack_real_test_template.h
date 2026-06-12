#ifndef CBLAS_GEMM_PACK_FN
#error CBLAS_GEMM_PACK_FN must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_LABEL
#error CBLAS_GEMM_PACK_LABEL must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_TYPE
#error CBLAS_GEMM_PACK_TYPE must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_ASSERT_EQ
#error CBLAS_GEMM_PACK_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <string.h>

#define CBLAS_GEMM_PACK_COMPARE_REAL_IEEE(actual, expected, length)                                                    \
    _Generic(*(actual), float: compare_float_array_ieee, double: compare_double_array_ieee)(                           \
        (actual), (expected), (length), _Generic(*(actual), float: 0.0F, double: 0.0))

static void test_identifier_zero_defaults_to_a_and_preserves_nan_guards(void) {
    TEST_SUITE(CBLAS_GEMM_PACK_LABEL " basic");
    TEST_CASE(CBLAS_GEMM_PACK_LABEL
              ": identifier zero defaults to A and row-major/transpose input preserves NAN guards");
    {
        const int order = 101;
        const int identifier = 0;
        const int trans = 112;
        const int m = 2;
        const int n = 4;
        const int k = 3;
        const int pld = 99;
        const CBLAS_GEMM_PACK_TYPE alpha = 1.0;
        CBLAS_GEMM_PACK_TYPE src[8] = {1.0, -0.0, INFINITY, -INFINITY, -1.25, 4.5, 9.0, 10.0};
        CBLAS_GEMM_PACK_TYPE dest[8] = {NAN, -0.0, INFINITY, -INFINITY, NAN, 0.0, -INFINITY, INFINITY};
        CBLAS_GEMM_PACK_TYPE expected[8];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = src[index];
        }

        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 8), "identifier zero default A");
    }
}

static void test_identifier_b_scales_k_by_n_entries(void) {
    TEST_CASE(CBLAS_GEMM_PACK_LABEL ": identifier B scales k-by-n entries and ignores row-major/transpose/pld");
    {
        const int order = 102;
        const int identifier = 'b';
        const int trans = 111;
        const int m = 2;
        const int n = 3;
        const int k = 2;
        const int pld = -7;
        const CBLAS_GEMM_PACK_TYPE alpha = 0.5;
        CBLAS_GEMM_PACK_TYPE src[7] = {1.0, -0.0, INFINITY, -INFINITY, -1.25, NAN, 99.0};
        CBLAS_GEMM_PACK_TYPE dest[7] = {NAN, -0.0, INFINITY, -INFINITY, NAN, 0.0, -INFINITY};
        CBLAS_GEMM_PACK_TYPE expected[7];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = alpha * src[index];
        }

        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 7), "identifier B scaled copy");
    }
}

static void test_invalid_order_with_nonpositive_k_leaves_destination_unchanged(void) {
    TEST_CASE(CBLAS_GEMM_PACK_LABEL ": invalid order with nonpositive k quick return leaves destination unchanged");
    {
        const int order = -1;
        const int identifier = 'A';
        const int trans = 111;
        const int m = 2;
        const int n = 3;
        const int k = 0;
        const int pld = 2;
        const CBLAS_GEMM_PACK_TYPE alpha = 2.0;
        CBLAS_GEMM_PACK_TYPE src[4] = {1.0, -2.0, 0.5, 3.0};
        CBLAS_GEMM_PACK_TYPE dest[5] = {NAN, -0.0, INFINITY, -INFINITY, 3.0};
        CBLAS_GEMM_PACK_TYPE expected[5];

        memcpy(expected, dest, sizeof(dest));
        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 5), "nonpositive k unchanged");
    }
}

int main(void) {
    srand(42);
    test_identifier_zero_defaults_to_a_and_preserves_nan_guards();
    test_identifier_b_scales_k_by_n_entries();
    test_invalid_order_with_nonpositive_k_leaves_destination_unchanged();
    print_test_summary(CBLAS_GEMM_PACK_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
