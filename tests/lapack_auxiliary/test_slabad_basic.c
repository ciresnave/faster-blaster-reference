/* Tests for slabad_ */
#include "../test_common.h"
#include <float.h>

extern void slabad_(float *small, float *large);

static void test_slabad_no_adjustment(void) {
    TEST_SUITE("slabad_ unchanged path");
    TEST_CASE("Leaves normal IEEE bounds unchanged");
    {
        float small = FLT_MIN;
        float large = FLT_MAX;

        slabad_(&small, &large);

        ASSERT_EQ_FLT(small, FLT_MIN, 0.0F, "small unchanged");
        ASSERT_EQ_FLT(large, FLT_MAX, 0.0F, "large unchanged");
    }
}

static void test_slabad_does_not_clamp_small_when_exponent_range_is_ordinary(void) {
    TEST_SUITE("slabad_ no implicit clamping");
    TEST_CASE("Leaves subnormal-ish small values alone when exponent range test does not trigger");
    {
        float small = 1.0e-40F;
        float large = 1.0F;

        slabad_(&small, &large);

        ASSERT_EQ_FLT(small, 1.0e-40F, 0.0F, "small preserved");
        ASSERT_EQ_FLT(large, 1.0F, 0.0F, "large preserved");
    }
}

static void test_slabad_adjustment(void) {
    TEST_SUITE("slabad_ adjusted path");
    TEST_CASE("Applies square-root scaling when large has huge exponent range");
    {
        float small = 1.0e-30F;
        float large = __builtin_inff();

        slabad_(&small, &large);

        ASSERT_EQ_FLT(small, 1.0e-15F, 1.0e-6F, "small square-rooted");
        ASSERT_TRUE(large > FLT_MAX * 0.5F, "large remains huge after square root");
    }
}

int main(void) {
    srand(42);
    test_slabad_no_adjustment();
    test_slabad_does_not_clamp_small_when_exponent_range_is_ordinary();
    test_slabad_adjustment();
    print_test_summary("slabad_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
