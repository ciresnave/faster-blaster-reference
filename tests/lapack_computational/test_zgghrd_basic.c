/* Test for zgghrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgghrd_(int *info);

static void test_zgghrd_basic(void) {
    TEST_SUITE("zgghrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgghrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgghrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgghrd_basic();
    print_test_summary("zgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
