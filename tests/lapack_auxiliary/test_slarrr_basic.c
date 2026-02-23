/* Test for slarrr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb, float *wl, float *wu, int *nab, float *abstol, float *reltol, float *work, int *iwork, int *info);

static void test_slarrr_basic(void) {
    TEST_SUITE("slarrr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float e[1] = {0.0f};
    int m = 0;
    int wa = 0;
    int wb = 0;
    float wl[1] = {0.0f};
    float wu[1] = {0.0f};
    int nab = 0;
    float abstol[1] = {0.0f};
    float reltol[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        slarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "slarrr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrr_basic();
    print_test_summary("slarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
