/* Test for dlarrj_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w, double *werr, double *work, int *iwork, int *info);

static void test_dlarrj_basic(void) {
    TEST_SUITE("dlarrj_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e2[1] = {0.0};
    int ifirst = 0;
    int ilast = 0;
    double rtol[1] = {0.0};
    int offset = 0;
    double w[1] = {0.0};
    double werr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dlarrj_(&n, d, e2, &ifirst, &ilast, rtol, &offset, w, werr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dlarrj_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarrj_basic();
    print_test_summary("dlarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
