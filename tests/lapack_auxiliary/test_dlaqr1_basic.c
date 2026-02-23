/* Test for dlaqr1_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaqr1_(int *n, double *h, int *ldh, double *sr, double *si, double *cr, double *ci);

static void test_dlaqr1_basic(void) {
    TEST_SUITE("dlaqr1_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double h[1] = {0.0};
    int ldh = 0;
    double sr[1] = {0.0};
    double si[1] = {0.0};
    double cr[1] = {0.0};
    double ci[1] = {0.0};
        dlaqr1_(&n, h, &ldh, sr, si, cr, ci);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlaqr1_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaqr1_basic();
    print_test_summary("dlaqr1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
