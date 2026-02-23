/* Test for slacon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slacon_(int *n, float *v, float *x, float *est, int *kase);

static void test_slacon_basic(void) {
    TEST_SUITE("slacon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float v[1] = {0.0f};
    float x[1] = {0.0f};
    float est[1] = {0.0f};
    int kase = 0;
        slacon_(&n, v, x, est, &kase);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slacon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slacon_basic();
    print_test_summary("slacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
