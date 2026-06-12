/* Test for spttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_spttrf_basic(void) {
    TEST_SUITE("spttrf_ basic");

    TEST_CASE("negative order reports argument error");
    {
        int n = -1;
        float d[1] = {4.0F};
        float e[1] = {2.0F};
        int info = 0;

        spttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(-1, info, "spttrf negative n info");
    }

    TEST_CASE("n=0 quick-return preserves guards");
    {
        int n = 0;
        float d[1] = {NAN};
        float e[1] = {INFINITY};
        int info = -123;
        const float expected_d[1] = {NAN};
        const float expected_e[1] = {INFINITY};

        spttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "spttrf n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "spttrf preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "spttrf preserves e");
    }

    TEST_CASE("1x1 positive diagonal leaves data unchanged");
    {
        int n = 1;
        float d[1] = {4.0F};
        float e[1] = {9.0F};
        int info = -123;

        spttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "spttrf 1x1 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "spttrf 1x1 diagonal");
        ASSERT_EQ_FLT(e[0], 9.0F, 0.0F, "spttrf 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 factorization applies the tridiagonal recurrence");
    {
        int n = 2;
        float d[2] = {4.0F, 5.0F};
        float e[1] = {2.0F};
        int info = -123;

        spttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(0, info, "spttrf 2x2 info");
        ASSERT_EQ_FLT(d[0], 4.0F, 0.0F, "spttrf 2x2 d[0]");
        ASSERT_EQ_FLT(e[0], 0.5F, 1.0E-7F, "spttrf 2x2 e[0]");
        ASSERT_EQ_FLT(d[1], 4.0F, 1.0E-7F, "spttrf 2x2 d[1]");
    }

    TEST_CASE("nonpositive updated pivot reports the failing one-based index");
    {
        int n = 3;
        float d[3] = {4.0F, 5.0F, 1.0F};
        float e[2] = {2.0F, 3.0F};
        int info = -123;

        spttrf_(&n, d, e, &info);

        ASSERT_EQ_INT(3, info, "spttrf later pivot failure info");
        ASSERT_EQ_FLT(e[0], 0.5F, 1.0E-7F, "spttrf later pivot first multiplier");
        ASSERT_EQ_FLT(d[1], 4.0F, 1.0E-7F, "spttrf later pivot updated middle diagonal");
        ASSERT_EQ_FLT(e[1], 0.75F, 1.0E-7F, "spttrf later pivot second multiplier");
        ASSERT_EQ_FLT(d[2], -1.25F, 1.0E-6F, "spttrf later pivot updated failing diagonal");
    }
}

int main(void) {
    srand(42);
    test_spttrf_basic();
    print_test_summary("spttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
