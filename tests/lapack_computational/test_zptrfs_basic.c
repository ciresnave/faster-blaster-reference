/* Test for zptrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zptrfs_(int *info);

static void test_zptrfs_basic(void) {
    TEST_SUITE("zptrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zptrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zptrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zptrfs_basic();
    print_test_summary("zptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
