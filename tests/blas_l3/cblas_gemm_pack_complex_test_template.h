#ifndef CBLAS_GEMM_PACK_FN
#error CBLAS_GEMM_PACK_FN must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_LABEL
#error CBLAS_GEMM_PACK_LABEL must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_COMPLEX_TYPE
#error CBLAS_GEMM_PACK_COMPLEX_TYPE must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_COMPLEX_MAKE
#error CBLAS_GEMM_PACK_COMPLEX_MAKE must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_REAL_PART
#error CBLAS_GEMM_PACK_REAL_PART must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_IMAG_PART
#error CBLAS_GEMM_PACK_IMAG_PART must be defined before including this template.
#endif

#ifndef CBLAS_GEMM_PACK_ASSERT_PART
#error CBLAS_GEMM_PACK_ASSERT_PART must be defined before including this template.
#endif

#include "../test_common.h"
#include <math.h>
#include <string.h>

#define CBLAS_GEMM_PACK_COMPARE_COMPLEX_IEEE(actual, expected, length)                                                 \
    _Generic(*(actual),                                                                                                \
        float _Complex: compare_complex_float_array_ieee,                                                              \
        double _Complex: compare_complex_double_array_ieee)(                                                           \
        (actual), (expected), (length), _Generic(*(actual), float _Complex: 0.0F, double _Complex: 0.0))

static void test_identifier_zero_defaults_to_a_and_preserves_nan_guards(void) {
    TEST_SUITE(CBLAS_GEMM_PACK_LABEL " basic");
    TEST_CASE(CBLAS_GEMM_PACK_LABEL
              ": identifier zero defaults to A and row-major/transpose input preserves NAN guards");
    {
        const int order = 101;
        const int identifier = 0;
        const int trans = 113;
        const int m = 2;
        const int n = 4;
        const int k = 3;
        const int pld = 99;
        const CBLAS_GEMM_PACK_COMPLEX_TYPE alpha = CBLAS_GEMM_PACK_COMPLEX_MAKE(1.0, 0.0);
        CBLAS_GEMM_PACK_COMPLEX_TYPE src[8] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(1.0, -0.0),   CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(0.5, -1.5),   CBLAS_GEMM_PACK_COMPLEX_MAKE(-INFINITY, NAN),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(-1.25, 0.75), CBLAS_GEMM_PACK_COMPLEX_MAKE(4.5, -0.5),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(9.0, 1.0),    CBLAS_GEMM_PACK_COMPLEX_MAKE(10.0, -2.0)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE dest[8] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, -0.0),           CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, NAN),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(-INFINITY, 0.0),      CBLAS_GEMM_PACK_COMPLEX_MAKE(0.0, -0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, INFINITY),       CBLAS_GEMM_PACK_COMPLEX_MAKE(-0.0, 0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, -INFINITY), CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, NAN)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE expected[8];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = alpha * src[index];
        }

        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_COMPLEX_IEEE(dest, expected, 8), "identifier zero default A");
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
        const CBLAS_GEMM_PACK_COMPLEX_TYPE alpha = CBLAS_GEMM_PACK_COMPLEX_MAKE(0.5, -0.25);
        CBLAS_GEMM_PACK_COMPLEX_TYPE src[7] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(1.0, -0.0), CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, 0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(0.5, -1.5), CBLAS_GEMM_PACK_COMPLEX_MAKE(-1.25, 0.75),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(0.0, -0.0), CBLAS_GEMM_PACK_COMPLEX_MAKE(4.5, -0.5),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(99.0, 99.0)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE dest[7] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, -0.0),          CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, NAN),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(-INFINITY, 0.0),     CBLAS_GEMM_PACK_COMPLEX_MAKE(0.0, -0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, INFINITY),      CBLAS_GEMM_PACK_COMPLEX_MAKE(-0.0, 0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, -INFINITY)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE expected[7];

        memcpy(expected, dest, sizeof(dest));
        for (int index = 0; index < 6; ++index) {
            expected[index] = alpha * src[index];
        }

        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_COMPLEX_IEEE(dest, expected, 7), "identifier B scaled copy");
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
        const CBLAS_GEMM_PACK_COMPLEX_TYPE alpha = CBLAS_GEMM_PACK_COMPLEX_MAKE(2.0, -0.5);
        CBLAS_GEMM_PACK_COMPLEX_TYPE src[4] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(1.0, 0.5), CBLAS_GEMM_PACK_COMPLEX_MAKE(-2.0, 1.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(0.5, -1.5), CBLAS_GEMM_PACK_COMPLEX_MAKE(3.0, 0.25)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE dest[5] = {
            CBLAS_GEMM_PACK_COMPLEX_MAKE(NAN, -0.0), CBLAS_GEMM_PACK_COMPLEX_MAKE(INFINITY, -INFINITY),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(-INFINITY, NAN), CBLAS_GEMM_PACK_COMPLEX_MAKE(0.0, -0.0),
            CBLAS_GEMM_PACK_COMPLEX_MAKE(3.0, -1.0)};
        CBLAS_GEMM_PACK_COMPLEX_TYPE expected[5];

        memcpy(expected, dest, sizeof(dest));
        CBLAS_GEMM_PACK_FN(order, identifier, trans, m, n, k, alpha, src, pld, dest);
        ASSERT_TRUE(CBLAS_GEMM_PACK_COMPARE_COMPLEX_IEEE(dest, expected, 5), "nonpositive k unchanged");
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
