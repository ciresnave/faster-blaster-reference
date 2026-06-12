/* Deterministic tests for slamc3_. */
#include "../test_common.h"
#include <math.h>

extern float slamc3_(float *a, float *b);

static void test_slamc3_basic(void) {
    TEST_SUITE("slamc3_ basic");

    TEST_CASE("returns the ordinary floating-point sum");
    {
        float a = 1.5F;
        float b = 2.25F;

        ASSERT_EQ_FLT(slamc3_(&a, &b), 3.75F, 1.0e-6F, "slamc3_ simple sum");
    }

    TEST_CASE("handles cancellation through the hardware addition path");
    {
        float a = 1.0e20F;
        float b = -1.0e20F;

        ASSERT_EQ_FLT(slamc3_(&a, &b), 0.0F, 0.0F, "slamc3_ cancellation");
    }

    TEST_CASE("propagates infinities and NaNs like a normal addition");
    {
        float finite = 2.0F;
        float positive_inf = INFINITY;
        float quiet_nan = NAN;

        ASSERT_TRUE(isinf(slamc3_(&positive_inf, &finite)), "slamc3_ infinity propagation");
        ASSERT_TRUE(isnan(slamc3_(&quiet_nan, &finite)), "slamc3_ NaN propagation");
    }
}

int main(void) {
    srand(42);
    test_slamc3_basic();
    print_test_summary("slamc3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
