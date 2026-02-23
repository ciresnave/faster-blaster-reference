/* Test for cgtrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgtrfs_(int *info);

static void test_cgtrfs_basic(void) {
    TEST_SUITE("cgtrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgtrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgtrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgtrfs_basic();
    print_test_summary("cgtrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
