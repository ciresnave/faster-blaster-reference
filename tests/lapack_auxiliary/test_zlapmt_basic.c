/* Test for zlapmt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k);

static void test_zlapmt_basic(void) {
    TEST_SUITE("zlapmt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int forwrd = 0;
    int m = 0;
    int n = 0;
    double _Complex x[1] = {0.0};
    int ldx = 1;
    int k = 0;
        zlapmt_(&forwrd, &m, &n, x, &ldx, &k);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlapmt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlapmt_basic();
    print_test_summary("zlapmt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
