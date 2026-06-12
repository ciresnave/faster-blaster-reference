#ifndef GEMM_PACK_FN
#error GEMM_PACK_FN must be defined before including this template.
#endif

#ifndef GEMM_PACK_LABEL
#error GEMM_PACK_LABEL must be defined before including this template.
#endif

#ifndef GEMM_PACK_TYPE
#error GEMM_PACK_TYPE must be defined before including this template.
#endif

#ifndef GEMM_PACK_ASSERT_EQ
#error GEMM_PACK_ASSERT_EQ must be defined before including this template.
#endif

#ifndef GEMM_PACK_ASSERT_IEEE_EQ
#error GEMM_PACK_ASSERT_IEEE_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <string.h>

#define GEMM_PACK_COMPARE_REAL_IEEE(actual, expected, length)                                                          \
    _Generic(*(actual), float: compare_float_array_ieee, double: compare_double_array_ieee)(                           \
        (actual), (expected), (length), _Generic(*(actual), float: 0.0F, double: 0.0))

static void test_null_alpha_defaults_to_one_and_preserves_nan_guards_for_identifier_a(void) {
    TEST_SUITE(GEMM_PACK_LABEL " basic");
    TEST_CASE(GEMM_PACK_LABEL
              ": null alpha defaults to one and padded destination preserves NAN guards for identifier A");
    {
        const char trans = 'T';
        const int m = 2;
        const int n = 4;
        const int k = 3;
        const int pld = 99;
        GEMM_PACK_TYPE src[8] = {1.0, -0.0, INFINITY, -INFINITY, -1.25, NAN, 9.0, 10.0};
        GEMM_PACK_TYPE dest[8] = {NAN, -0.0, INFINITY, -INFINITY, NAN, 0.0, -INFINITY, INFINITY};
        GEMM_PACK_TYPE expected[8];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = src[index];
        }

        GEMM_PACK_FN(NULL, &trans, &m, &n, &k, NULL, src, &pld, dest);
        ASSERT_TRUE(GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 8), "identifier A default alpha");
    }
}

static void test_identifier_b_scales_k_by_n_entries_and_ignores_transpose_and_pld(void) {
    TEST_CASE(GEMM_PACK_LABEL ": identifier B scales k-by-n entries and ignores transpose/pld");
    {
        const char identifier = 'b';
        const char trans = 'N';
        const int m = 2;
        const int n = 3;
        const int k = 2;
        const int pld = -7;
        const GEMM_PACK_TYPE alpha = 0.5;
        GEMM_PACK_TYPE src[7] = {1.0, -0.0, INFINITY, -INFINITY, -1.25, NAN, 99.0};
        GEMM_PACK_TYPE dest[7] = {NAN, -0.0, INFINITY, -INFINITY, NAN, 0.0, -INFINITY};
        GEMM_PACK_TYPE expected[7];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = alpha * src[index];
        }

        GEMM_PACK_FN(&identifier, &trans, &m, &n, &k, &alpha, src, &pld, dest);
        ASSERT_TRUE(GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 7), "identifier B scaled copy");
    }
}

static void test_unknown_identifier_defaults_to_b_dimensions(void) {
    TEST_CASE(GEMM_PACK_LABEL ": unknown identifier defaults to B dimensions");
    {
        const char identifier = '?';
        const char trans = 'T';
        const int m = 4;
        const int n = 3;
        const int k = 2;
        const int pld = 17;
        const GEMM_PACK_TYPE alpha = 2.0;
        GEMM_PACK_TYPE src[7] = {1.0, -0.0, INFINITY, -INFINITY, -1.25, NAN, 99.0};
        GEMM_PACK_TYPE dest[7] = {NAN, -0.0, INFINITY, -INFINITY, NAN, 0.0, -INFINITY};
        GEMM_PACK_TYPE expected[7];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = alpha * src[index];
        }

        GEMM_PACK_FN(&identifier, &trans, &m, &n, &k, &alpha, src, &pld, dest);
        ASSERT_TRUE(GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 7), "unknown identifier uses B dimensions");
    }
}

static void test_zero_k_quick_return_leaves_destination_unchanged(void) {
    TEST_CASE(GEMM_PACK_LABEL ": zero k quick return leaves destination unchanged");
    {
        const char identifier = 'A';
        const char trans = 'N';
        const int m = 2;
        const int n = 3;
        const int k = 0;
        const int pld = 2;
        const GEMM_PACK_TYPE alpha = 2.0;
        GEMM_PACK_TYPE src[4] = {1.0, -2.0, 0.5, 3.0};
        GEMM_PACK_TYPE dest[5] = {NAN, -0.0, INFINITY, -INFINITY, 1.0};
        GEMM_PACK_TYPE expected[5] = {NAN, -0.0, INFINITY, -INFINITY, 1.0};

        GEMM_PACK_FN(&identifier, &trans, &m, &n, &k, &alpha, src, &pld, dest);
        ASSERT_TRUE(GEMM_PACK_COMPARE_REAL_IEEE(dest, expected, 5), "zero k unchanged");
    }
}

int main(void) {
    srand(42);
    test_null_alpha_defaults_to_one_and_preserves_nan_guards_for_identifier_a();
    test_identifier_b_scales_k_by_n_entries_and_ignores_transpose_and_pld();
    test_unknown_identifier_defaults_to_b_dimensions();
    test_zero_k_quick_return_leaves_destination_unchanged();
    print_test_summary(GEMM_PACK_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
