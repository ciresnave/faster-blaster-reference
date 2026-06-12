/* Test for spertb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void spertb_(int *n, float *d, float *e, float *sep, float *bound);

static void test_spertb_basic(void) {
    TEST_SUITE("spertb_ basic");

    TEST_CASE("computes the current perturbation bound from tridiagonal row sums");
    {
        int n = 3;
        float d[3] = {2.0F, -4.0F, 1.0F};
        float e[2] = {1.0F, 2.0F};
        float sep = 0.5F;
        float bound = 0.0F;

        spertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_FLT(bound, 1.66893006e-6F, 1.0e-11F, "bound formula");
    }

    TEST_CASE("small separation clamps the denominator to epsilon");
    {
        int n = 3;
        float d[3] = {2.0F, -4.0F, 1.0F};
        float e[2] = {1.0F, 2.0F};
        float sep = 0.0F;
        float bound = 0.0F;

        spertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_FLT(bound, 7.0F, 1.0e-6F, "clamped denominator bound");
    }

    TEST_CASE("non-positive n leaves bound unchanged");
    {
        int n = 0;
        float d[1] = {1.0F};
        float e[1] = {1.0F};
        float sep = 1.0F;
        float bound = 9.0F;

        spertb_(&n, d, e, &sep, &bound);
        ASSERT_EQ_FLT(bound, 9.0F, 0.0F, "quick return bound");
    }
}

int main(void) {
    srand(42);
    test_spertb_basic();
    print_test_summary("spertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
