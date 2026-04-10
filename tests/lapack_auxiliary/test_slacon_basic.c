/* Tests for slacon_ */
#include "../test_common.h"

extern void slacon_(int *n, float *v, float *x, float *est, int *kase);

static void test_slacon_basic(void) {
    TEST_SUITE("slacon_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, NULL, NULL, &est, &kase);

        ASSERT_EQ_INT(0, kase, "slacon_ quick return kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "slacon_ quick return est");
    }

    TEST_CASE("Initialization produces normalized iterate");
    {
        int n = 2;
        float v[2] = {0.0F, 0.0F};
        float x[2] = {0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "slacon_ initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "slacon_ initial est");
        ASSERT_EQ_FLT(x[0], 0.70710678F, 1.0e-6F, "slacon_ x0");
        ASSERT_EQ_FLT(x[1], 0.70710678F, 1.0e-6F, "slacon_ x1");
    }

    TEST_CASE("Iteration updates estimate and terminates");
    {
        int n = 2;
        float v[2] = {0.0F, 0.0F};
        float x[2] = {0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);
        v[0] = 3.0F;
        v[1] = 4.0F;
        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "slacon_ second kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-6F, "slacon_ second est");

        slacon_(&n, v, x, &est, &kase);
        slacon_(&n, v, x, &est, &kase);
        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(0, kase, "slacon_ final kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-6F, "slacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_slacon_basic();
    print_test_summary("slacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
