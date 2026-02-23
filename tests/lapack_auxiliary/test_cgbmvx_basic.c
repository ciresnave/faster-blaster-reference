/* Test for cgbmvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbmvx_(int *n, int *info);

static void test_cgbmvx_basic(void) {
    TEST_SUITE("cgbmvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cgbmvx_(&n, &info);
    ASSERT_TRUE(info == 0, "cgbmvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgbmvx_basic();
    print_test_summary("cgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
