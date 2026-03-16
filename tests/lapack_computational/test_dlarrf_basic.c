/* Test for dlarrf_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlarrf_(int *n, double *d, double *l, double *ld,
    int *clstrt, int *clend, double *w, double *wgap, double *werr,
    double *spdiam, double *clgap, double *pivmin, double *sigma,
    double *dplus, double *lplus, double *work, int *info);

static void test_dlarrf_basic(void) {
    TEST_SUITE("dlarrf_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, clstrt = 1, clend = 0, info = 0;
        double d[1] = {0}, l[1] = {0}, ld[1] = {0};
        double w[1] = {0}, wgap[1] = {0}, werr[1] = {0};
        double spdiam = 0, clgap = 0, pivmin = 0, sigma = 0;
        double dplus[1] = {0}, lplus[1] = {0}, work[1] = {0};
        dlarrf_(&n, d, l, ld, &clstrt, &clend, w, wgap, werr,
                &spdiam, &clgap, &pivmin, &sigma, dplus, lplus, work, &info);
        ASSERT_TRUE(info < 0, "dlarrf_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dlarrf_basic();
    print_test_summary("dlarrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
