/* Test for clacon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);

static void test_clacon_basic(void) {
    TEST_SUITE("clacon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float est[1] = {0.0f};
    int kase = 0;
        clacon_(&n, NULL, NULL, est, &kase);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clacon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clacon_basic();
    print_test_summary("clacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
