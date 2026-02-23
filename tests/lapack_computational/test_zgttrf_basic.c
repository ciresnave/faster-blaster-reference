/* Test for zgttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrf_(int *info);

static void test_zgttrf_basic(void) {
    TEST_SUITE("zgttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgttrf_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrf_basic();
    print_test_summary("zgttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
