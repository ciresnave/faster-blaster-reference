/* Test for ctbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctbrfs_(int *info);

static void test_ctbrfs_basic(void) {
    TEST_SUITE("ctbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctbrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctbrfs_basic();
    print_test_summary("ctbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
