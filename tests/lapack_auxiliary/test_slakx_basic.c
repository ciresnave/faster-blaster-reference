/* Tests for slakx_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slakx_(int *n, float *d, float *e, int *k, float *c, float *s, float *xmin, float *xmax);

static void test_slakx_basic(void) {
    TEST_SUITE("slakx_ basic");

    TEST_CASE("n less than one zeros both bounds");
    {
        int n = 0;
        int k = 1;
        float d[1] = {1.0F};
        float e[1] = {2.0F};
        float c = -3.0F;
        float s = 4.0F;
        float xmin = 7.0F;
        float xmax = 8.0F;

        slakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_FLT(xmin, 0.0F, 0.0F, "slakx n<1 xmin");
        ASSERT_EQ_FLT(xmax, 0.0F, 0.0F, "slakx n<1 xmax");
    }

    TEST_CASE("bounds expand by absolute center plus absolute shift");
    {
        int n = 3;
        int k = 2;
        float d[3] = {1.0F, 2.0F, 3.0F};
        float e[2] = {4.0F, 5.0F};
        float c = 2.0F;
        float s = -1.5F;
        float xmin = 0.0F;
        float xmax = 0.0F;

        slakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_FLT(xmin, -1.5F, 0.0F, "slakx shifted xmin");
        ASSERT_EQ_FLT(xmax, 5.5F, 0.0F, "slakx shifted xmax");
    }

    TEST_CASE("negative center still uses absolute radius components");
    {
        int n = 2;
        int k = 1;
        float d[2] = {1.0F, 2.0F};
        float e[1] = {3.0F};
        float c = -3.0F;
        float s = 1.0F;
        float xmin = 0.0F;
        float xmax = 0.0F;

        slakx_(&n, d, e, &k, &c, &s, &xmin, &xmax);

        ASSERT_EQ_FLT(xmin, -7.0F, 0.0F, "slakx negative center xmin");
        ASSERT_EQ_FLT(xmax, 1.0F, 0.0F, "slakx negative center xmax");
    }
}

int main(void) {
    srand(42);
    test_slakx_basic();
    print_test_summary("slakx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
