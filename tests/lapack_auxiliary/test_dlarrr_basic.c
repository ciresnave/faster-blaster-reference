/* Test for dlarrr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrr_(int *n, double *d, double *e, int *m, int *wa, int *wb, double *wl, double *wu, int *nab, double *abstol, double *reltol, double *work, int *iwork, int *info);

static void test_dlarrr_basic(void) {
    TEST_SUITE("dlarrr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    int m = 0;
    int wa = 0;
    int wb = 0;
    double wl[1] = {0.0};
    double wu[1] = {0.0};
    int nab = 0;
    double abstol[1] = {0.0};
    double reltol[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dlarrr_(&n, d, e, &m, &wa, &wb, wl, wu, &nab, abstol, reltol, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "dlarrr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrr_basic();
    print_test_summary("dlarrr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
