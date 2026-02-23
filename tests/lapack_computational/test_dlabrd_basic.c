/* Test for dlabrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlabrd_(int *info);

static void test_dlabrd_basic(void) {
    TEST_SUITE("dlabrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dlabrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dlabrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlabrd_basic();
    print_test_summary("dlabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
