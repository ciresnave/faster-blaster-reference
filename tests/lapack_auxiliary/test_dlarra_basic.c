/* Test for dlarra_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarra_(int *n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2);

static void test_dlarra_basic(void) {
    TEST_SUITE("dlarra_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    double e2[1] = {0.0};
    int spltpnt = 0;
    double rtol1[1] = {0.0};
    double rtol2[1] = {0.0};
        dlarra_(&n, d, e, e2, &spltpnt, rtol1, rtol2);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlarra_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarra_basic();
    print_test_summary("dlarra_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
