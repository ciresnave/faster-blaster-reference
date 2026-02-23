/* Test for dgbmvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgbmvx_(int *n, int *info);

static void test_dgbmvx_basic(void) {
    TEST_SUITE("dgbmvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        dgbmvx_(&n, &info);
    ASSERT_TRUE(info == 0, "dgbmvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgbmvx_basic();
    print_test_summary("dgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
