/* Test for dlarrb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam, int *twist, int *info);

static void test_dlarrb_basic(void) {
    TEST_SUITE("dlarrb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double lld[1] = {0.0};
    int ifirst = 0;
    int ilast = 0;
    double rtol1[1] = {0.0};
    double rtol2[1] = {0.0};
    int offset = 0;
    double w[1] = {0.0};
    double wgap[1] = {0.0};
    double werr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    double pivmin[1] = {0.0};
    double spdiam[1] = {0.0};
    int twist = 0;
    int info = 0;
        dlarrb_(&n, d, lld, &ifirst, &ilast, rtol1, rtol2, &offset, w, wgap, werr, work, &iwork, pivmin, spdiam, &twist, &info);
    ASSERT_TRUE(info == 0, "dlarrb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrb_basic();
    print_test_summary("dlarrb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
