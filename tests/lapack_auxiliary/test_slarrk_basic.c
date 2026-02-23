/* Test for slarrk_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrk_(int *n, int *kl, int *ku, float *gl, float *gu, float *d, float *e2, float *pivmin, float *reltol, float *w, float *werr, int *info);

static void test_slarrk_basic(void) {
    TEST_SUITE("slarrk_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    float gl[1] = {0.0f};
    float gu[1] = {0.0f};
    float d[1] = {0.0f};
    float e2[1] = {0.0f};
    float pivmin[1] = {0.0f};
    float reltol[1] = {0.0f};
    float w[1] = {0.0f};
    float werr[1] = {0.0f};
    int info = 0;
        slarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);
    ASSERT_TRUE(info == 0, "slarrk_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrk_basic();
    print_test_summary("slarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
