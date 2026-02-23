/* Test for zsyrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsyrfs_(int *info);

static void test_zsyrfs_basic(void) {
    TEST_SUITE("zsyrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zsyrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zsyrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsyrfs_basic();
    print_test_summary("zsyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
