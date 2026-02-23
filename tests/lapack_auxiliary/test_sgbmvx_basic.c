/* Test for sgbmvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbmvx_(int *n, int *info);

static void test_sgbmvx_basic(void) {
    TEST_SUITE("sgbmvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        sgbmvx_(&n, &info);
    ASSERT_TRUE(info == 0, "sgbmvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbmvx_basic();
    print_test_summary("sgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
