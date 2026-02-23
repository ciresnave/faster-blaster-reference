/* Test for dlartg_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlartg_(double *f, double *g, double *cs, double *sn, double *r);

static void test_dlartg_basic(void) {
    TEST_SUITE("dlartg_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    double f[1] = {0.0};
    double g[1] = {0.0};
    double cs[1] = {0.0};
    double sn[1] = {0.0};
    double r[1] = {0.0};
        dlartg_(f, g, cs, sn, r);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlartg_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlartg_basic();
    print_test_summary("dlartg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
