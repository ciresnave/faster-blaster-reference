/* Test for slarrk_ */
#include "../test_common.h"

extern void slarrk_(int *n, int *kl, int *ku, float *gl, float *gu, float *d, float *e2, float *pivmin, float *reltol, float *w, float *werr, int *info);

static void test_slarrk_basic(void) {
    TEST_SUITE("slarrk_ basic");
    TEST_CASE("Quick returns for empty input");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    float gl[1] = {0.0F};
    float gu[1] = {0.0F};
    float d[1] = {0.0F};
    float e2[1] = {0.0F};
    float pivmin[1] = {0.0F};
    float reltol[1] = {0.0f};
    float w[1] = {0.0F};
    float werr[1] = {0.0F};
    int info = 0;
        slarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);
    ASSERT_TRUE(info == 0, "slarrk_ smoke test (n=0)");
    ASSERT_EQ_FLT(0.0F, w[0], 0.0F, "slarrk empty w");
    ASSERT_EQ_FLT(0.0F, werr[0], 0.0F, "slarrk empty werr");
    }
    TEST_CASE("Approximates kth eigenvalue by bisection");
    {
        int n = 4;
        int kl = 2;
        int ku = 2;
        float gl[1] = {0.0F};
        float gu[1] = {8.0F};
        float d[4] = {1.0F, 2.0F, 4.0F, 7.0F};
        float e2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float pivmin[1] = {1.0e-5F};
        float reltol[1] = {1.0e-4F};
        float w[1] = {0.0F};
        float werr[1] = {0.0F};
        int info = -1;

        slarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);

        ASSERT_EQ_INT(0, info, "slarrk bisection info");
        ASSERT_EQ_FLT(2.0F, w[0], 5.0e-2F, "slarrk second eigenvalue estimate");
        ASSERT_TRUE(werr[0] > 0.0F, "slarrk positive error bound");
    }
}

int main(void) {
    srand(42);
    test_slarrk_basic();
    print_test_summary("slarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
