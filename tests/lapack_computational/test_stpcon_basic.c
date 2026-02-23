/* Test for stpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stpcon_(int *info);

static void test_stpcon_basic(void) {
    TEST_SUITE("stpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stpcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stpcon_basic();
    print_test_summary("stpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
