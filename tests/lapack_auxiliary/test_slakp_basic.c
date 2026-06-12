/* Tests for slakp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slakp_(int *n, float *d, float *e, int *k, float *z, float *w, float *lambd, float *relerr);

static void test_slakp_basic(void) {
    TEST_SUITE("slakp_ basic");

    TEST_CASE("n less than one returns zero relative error");
    {
        int n = 0;
        int k = 2;
        float d[2] = {1.0F, 2.0F};
        float e[1] = {3.0F};
        float z[2] = {4.0F, 5.0F};
        float w = -6.0F;
        float lambd = 2.0F;
        float relerr = -1.0F;

        slakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_FLT(relerr, 0.0F, 0.0F, "slakp n<1 relerr");
    }

    TEST_CASE("nonzero denominator returns absolute ratio");
    {
        int n = 3;
        int k = 1;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e[2] = {4.0F, 5.0F};
        float z[3] = {6.0F, 7.0F, 8.0F};
        float w = -3.0F;
        float lambd = -12.0F;
        float relerr = 0.0F;

        slakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_FLT(relerr, 0.25F, 0.0F, "slakp abs ratio");
    }

    TEST_CASE("zero denominator falls back to absolute numerator");
    {
        int n = 2;
        int k = 1;
        float d[2] = {1.0F, 2.0F};
        float e[1] = {3.0F};
        float z[2] = {4.0F, 5.0F};
        float w = -3.5F;
        float lambd = 0.0F;
        float relerr = 0.0F;

        slakp_(&n, d, e, &k, z, &w, &lambd, &relerr);

        ASSERT_EQ_FLT(relerr, 3.5F, 0.0F, "slakp zero denominator fallback");
    }
}

int main(void) {
    srand(42);
    test_slakp_basic();
    print_test_summary("slakp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
