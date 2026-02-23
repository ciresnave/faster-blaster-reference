/* Test for csygvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csygvx_(int *n, int *info);

static void test_csygvx_basic(void) {
    TEST_SUITE("csygvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        csygvx_(&n, &info);
    ASSERT_TRUE(info == 0, "csygvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csygvx_basic();
    print_test_summary("csygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
