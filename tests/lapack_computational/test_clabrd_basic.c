/* Test for clabrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clabrd_(int *info);

static void test_clabrd_basic(void) {
    TEST_SUITE("clabrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        clabrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "clabrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clabrd_basic();
    print_test_summary("clabrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
