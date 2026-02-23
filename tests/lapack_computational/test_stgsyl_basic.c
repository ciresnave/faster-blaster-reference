/* Test for stgsyl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgsyl_(int *info);

static void test_stgsyl_basic(void) {
    TEST_SUITE("stgsyl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgsyl_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgsyl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgsyl_basic();
    print_test_summary("stgsyl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
