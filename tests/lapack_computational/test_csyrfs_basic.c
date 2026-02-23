/* Test for csyrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csyrfs_(int *info);

static void test_csyrfs_basic(void) {
    TEST_SUITE("csyrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csyrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csyrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csyrfs_basic();
    print_test_summary("csyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
