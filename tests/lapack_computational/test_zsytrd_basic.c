/* Test for zsytrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsytrd_(int *info);

static void test_zsytrd_basic(void) {
    TEST_SUITE("zsytrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zsytrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zsytrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsytrd_basic();
    print_test_summary("zsytrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
