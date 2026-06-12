/* Deterministic tests for dlamc3_. */
#include "../test_common.h"
#include <math.h>

extern double dlamc3_(double *a, double *b);

static void test_dlamc3_basic(void) {
    TEST_SUITE("dlamc3_ basic");

    TEST_CASE("returns the ordinary floating-point sum");
    {
        double a = 1.5;
        double b = 2.25;

        ASSERT_EQ_DBL(dlamc3_(&a, &b), 3.75, 1.0e-12, "dlamc3_ simple sum");
    }

    TEST_CASE("handles cancellation through the hardware addition path");
    {
        double a = 1.0e300;
        double b = -1.0e300;

        ASSERT_EQ_DBL(dlamc3_(&a, &b), 0.0, 0.0, "dlamc3_ cancellation");
    }

    TEST_CASE("propagates infinities and NaNs like a normal addition");
    {
        double finite = 2.0;
        double positive_inf = INFINITY;
        double quiet_nan = NAN;

        ASSERT_TRUE(isinf(dlamc3_(&positive_inf, &finite)), "dlamc3_ infinity propagation");
        ASSERT_TRUE(isnan(dlamc3_(&quiet_nan, &finite)), "dlamc3_ NaN propagation");
    }
}

int main(void) {
    srand(42);
    test_dlamc3_basic();
    print_test_summary("dlamc3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
