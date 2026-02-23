/* Test for slarrb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset, float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam, int *twist, int *info);

static void test_slarrb_basic(void) {
    TEST_SUITE("slarrb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float lld[1] = {0.0f};
    int ifirst = 0;
    int ilast = 0;
    float rtol1[1] = {0.0f};
    float rtol2[1] = {0.0f};
    int offset = 0;
    float w[1] = {0.0f};
    float wgap[1] = {0.0f};
    float werr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    float pivmin[1] = {0.0f};
    float spdiam[1] = {0.0f};
    int twist = 0;
    int info = 0;
        slarrb_(&n, d, lld, &ifirst, &ilast, rtol1, rtol2, &offset, w, wgap, werr, work, &iwork, pivmin, spdiam, &twist, &info);
    ASSERT_TRUE(info == 0, "slarrb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrb_basic();
    print_test_summary("slarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
