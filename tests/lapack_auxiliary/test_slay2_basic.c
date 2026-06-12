/* Test for slay2_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slay2_(float *a, float *b, float *c, float *rt1, float *rt2);

static void test_slay2_basic(void) {
    TEST_SUITE("slay2_ basic");
    TEST_CASE("computes exact roots for a non-trivial symmetric matrix");
    {
        float a = 2.0F;
        float b = 1.0F;
        float c = 2.0F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slay2_(&a, &b, &c, &rt1, &rt2);
        ASSERT_EQ_FLT(rt1, 3.0F, 1e-6F, "non-trivial rt1");
        ASSERT_EQ_FLT(rt2, 1.0F, 1e-6F, "non-trivial rt2");
    }

    TEST_CASE("zero off-diagonal returns a repeated diagonal root");
    {
        float a = 2.5F;
        float b = 0.0F;
        float c = 2.5F;
        float rt1 = 0.0F;
        float rt2 = 0.0F;

        slay2_(&a, &b, &c, &rt1, &rt2);
        ASSERT_EQ_FLT(rt1, 2.5F, 1e-6F, "repeated root rt1");
        ASSERT_EQ_FLT(rt2, 2.5F, 1e-6F, "repeated root rt2");
    }
}

int main(void) {
    srand(42);
    test_slay2_basic();
    print_test_summary("slay2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
