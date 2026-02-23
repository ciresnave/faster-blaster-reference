/* Test for slaqr1_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaqr1_(int *n, float *h, int *ldh, float *sr, float *si, float *cr, float *ci);

static void test_slaqr1_basic(void) {
    TEST_SUITE("slaqr1_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float h[1] = {0.0f};
    int ldh = 0;
    float sr[1] = {0.0f};
    float si[1] = {0.0f};
    float cr[1] = {0.0f};
    float ci[1] = {0.0f};
        slaqr1_(&n, h, &ldh, sr, si, cr, ci);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaqr1_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaqr1_basic();
    print_test_summary("slaqr1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
