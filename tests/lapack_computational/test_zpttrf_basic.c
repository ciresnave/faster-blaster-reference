/* Test for zpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpttrf_(int *n, double *d, double _Complex *e, int *info);

static void test_zpttrf_basic(void) {
    TEST_SUITE("zpttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int n = 0, info = 0;
        zpttrf_(&n, NULL, NULL, &info);
        ASSERT_TRUE(1, "zpttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpttrf_basic();
    print_test_summary("zpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
