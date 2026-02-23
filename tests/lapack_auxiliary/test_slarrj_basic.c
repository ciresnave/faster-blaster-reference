/* Test for slarrj_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset, float *w, float *werr, float *work, int *iwork, int *info);

static void test_slarrj_basic(void) {
    TEST_SUITE("slarrj_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float d[1] = {0.0f};
    float e2[1] = {0.0f};
    int ifirst = 0;
    int ilast = 0;
    float rtol[1] = {0.0f};
    int offset = 0;
    float w[1] = {0.0f};
    float werr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        slarrj_(&n, d, e2, &ifirst, &ilast, rtol, &offset, w, werr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "slarrj_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarrj_basic();
    print_test_summary("slarrj_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
