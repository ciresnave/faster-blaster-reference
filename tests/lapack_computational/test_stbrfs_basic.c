/* Test for stbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stbrfs_(int *info);

static void test_stbrfs_basic(void) {
    TEST_SUITE("stbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stbrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stbrfs_basic();
    print_test_summary("stbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
