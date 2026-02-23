/* Test for csygvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csygvd_(int *n, int *info);

static void test_csygvd_basic(void) {
    TEST_SUITE("csygvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        csygvd_(&n, &info);
    ASSERT_TRUE(info == 0, "csygvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csygvd_basic();
    print_test_summary("csygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
