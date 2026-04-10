/* Tests for clacon_ */
#include "../test_common.h"

extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);

static void test_clacon_basic(void) {
    TEST_SUITE("clacon_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, NULL, NULL, &est, &kase);

        ASSERT_EQ_INT(0, kase, "clacon_ quick return kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "clacon_ quick return est");
    }

    TEST_CASE("Initialization produces normalized iterate");
    {
        int n = 2;
        float _Complex v[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "clacon_ initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "clacon_ initial est");
        ASSERT_EQ_FLT(crealf(x[0]), 0.70710678F, 1.0e-6F, "clacon_ x0 real");
        ASSERT_EQ_FLT(cimagf(x[0]), 0.0F, 1.0e-6F, "clacon_ x0 imag");
        ASSERT_EQ_FLT(crealf(x[1]), 0.70710678F, 1.0e-6F, "clacon_ x1 real");
        ASSERT_EQ_FLT(cimagf(x[1]), 0.0F, 1.0e-6F, "clacon_ x1 imag");
    }

    TEST_CASE("Iteration updates estimate and terminates");
    {
        int n = 2;
        float _Complex v[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float _Complex x[2] = {(0.0F + (0.0F * _Complex_I)), (0.0F + (0.0F * _Complex_I))};
        float est = -1.0F;
        int kase = 0;

        clacon_(&n, v, x, &est, &kase);
        v[0] = 3.0F + (4.0F * _Complex_I);
        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "clacon_ second kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-6F, "clacon_ second est");

        clacon_(&n, v, x, &est, &kase);
        clacon_(&n, v, x, &est, &kase);
        clacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(0, kase, "clacon_ final kase");
        ASSERT_EQ_FLT(est, 5.0F, 1.0e-6F, "clacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_clacon_basic();
    print_test_summary("clacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
