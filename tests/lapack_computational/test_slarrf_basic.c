/* Test for slarrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slarrf_(int *n, float *d, float *l, float *ld,
    int *clstrt, int *clend, float *w, float *wgap, float *werr,
    float *spdiam, float *clgap, float *pivmin, float *sigma,
    float *dplus, float *lplus, float *work, int *info);

static void test_slarrf_basic(void) {
    TEST_SUITE("slarrf_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, clstrt = 1, clend = 0, info = 0;
        float d[1] = {0}, l[1] = {0}, ld[1] = {0};
        float w[1] = {0}, wgap[1] = {0}, werr[1] = {0};
        float spdiam = 0, clgap = 0, pivmin = 0, sigma = 0;
        float dplus[1] = {0}, lplus[1] = {0}, work[1] = {0};
        slarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr,
                &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work, &info);
        ASSERT_TRUE(info < 0, "slarrf_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_slarrf_basic();
    print_test_summary("slarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
