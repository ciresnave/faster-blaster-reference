/* Test for csygv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csygv_(int *n, int *info);

static void test_csygv_basic(void) {
    TEST_SUITE("csygv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        csygv_(&n, &info);
    ASSERT_TRUE(info == 0, "csygv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csygv_basic();
    print_test_summary("csygv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
