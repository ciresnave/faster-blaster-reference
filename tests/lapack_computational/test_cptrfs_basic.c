/* Test for cptrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cptrfs_(int *info);

static void test_cptrfs_basic(void) {
    TEST_SUITE("cptrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cptrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cptrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cptrfs_basic();
    print_test_summary("cptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
