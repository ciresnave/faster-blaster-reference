/* Tests for slacon_ */
#include "../test_common.h"

extern void slacon_(int *n, float *v, float *x, float *est, int *kase);

static void fb_apply_diag_sa(int n, const float *diag, float *x) {
    for (int i = 0; i < n; ++i) {
        x[i] = diag[i] * x[i];
    }
}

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

    TEST_CASE("Initialization produces a uniform iterate");
    {
        int n = 3;
        float v[3] = {0.0F, 0.0F, 0.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float est = -1.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(1, kase, "slacon_ initial kase");
        ASSERT_EQ_FLT(est, 0.0F, 1.0e-6F, "slacon_ initial est");
        ASSERT_EQ_FLT(x[0], 1.0F / 3.0F, 1.0e-6F, "slacon_ x0");
        ASSERT_EQ_FLT(x[1], 1.0F / 3.0F, 1.0e-6F, "slacon_ x1");
        ASSERT_EQ_FLT(x[2], 1.0F / 3.0F, 1.0e-6F, "slacon_ x2");
    }

    TEST_CASE("Reverse communication estimates a diagonal real matrix norm");
    {
        int n = 3;
        float diag[3] = {2.0F, -3.0F, 1.0F};
        float v[3] = {0.0F, 0.0F, 0.0F};
        float x[3] = {0.0F, 0.0F, 0.0F};
        float est = 0.0F;
        int kase = 0;

        slacon_(&n, v, x, &est, &kase);
        fb_apply_diag_sa(n, diag, x);
        slacon_(&n, v, x, &est, &kase);

        ASSERT_EQ_INT(2, kase, "slacon_ second kase");
        ASSERT_EQ_FLT(est, 2.0F, 1.0e-6F, "slacon_ second est");
        ASSERT_EQ_FLT(x[0], 1.0F, 0.0F, "slacon_ sign x0");
        ASSERT_EQ_FLT(x[1], -1.0F, 0.0F, "slacon_ sign x1");
        ASSERT_EQ_FLT(x[2], 1.0F, 0.0F, "slacon_ sign x2");

        fb_apply_diag_sa(n, diag, x);
        slacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(1, kase, "slacon_ third kase");
        ASSERT_EQ_FLT(x[0], 0.0F, 0.0F, "slacon_ basis x0");
        ASSERT_EQ_FLT(x[1], 1.0F, 0.0F, "slacon_ basis x1");
        ASSERT_EQ_FLT(x[2], 0.0F, 0.0F, "slacon_ basis x2");

        fb_apply_diag_sa(n, diag, x);
        slacon_(&n, v, x, &est, &kase);
        ASSERT_EQ_INT(0, kase, "slacon_ final kase");
        ASSERT_EQ_FLT(est, 3.0F, 1.0e-6F, "slacon_ final est");
    }
}

int main(void) {
    srand(42);
    test_slacon_basic();
    print_test_summary("slacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
