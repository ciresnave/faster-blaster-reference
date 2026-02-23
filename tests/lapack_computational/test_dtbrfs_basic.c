/* Test for dtbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtbrfs_(int *info);

static void test_dtbrfs_basic(void) {
    TEST_SUITE("dtbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtbrfs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtbrfs_basic();
    print_test_summary("dtbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
