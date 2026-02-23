/* Test for dlarrk_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrk_(int *n, int *kl, int *ku, double *gl, double *gu, double *d, double *e2, double *pivmin, double *reltol, double *w, double *werr, int *info);

static void test_dlarrk_basic(void) {
    TEST_SUITE("dlarrk_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    double gl[1] = {0.0};
    double gu[1] = {0.0};
    double d[1] = {0.0};
    double e2[1] = {0.0};
    double pivmin[1] = {0.0};
    double reltol[1] = {0.0};
    double w[1] = {0.0};
    double werr[1] = {0.0};
    int info = 0;
        dlarrk_(&n, &kl, &ku, gl, gu, d, e2, pivmin, reltol, w, werr, &info);
    ASSERT_TRUE(info == 0, "dlarrk_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrk_basic();
    print_test_summary("dlarrk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
