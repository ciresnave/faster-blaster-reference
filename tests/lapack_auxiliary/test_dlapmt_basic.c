/* Test for dlapmt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlapmt_(int *forwrd, int *m, int *n, double *x, int *ldx, int *k);

static void test_dlapmt_basic(void) {
    TEST_SUITE("dlapmt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int forwrd = 0;
    int m = 0;
    int n = 0;
    double x[1] = {0.0};
    int ldx = 1;
    int k = 0;
        dlapmt_(&forwrd, &m, &n, x, &ldx, &k);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlapmt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlapmt_basic();
    print_test_summary("dlapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
