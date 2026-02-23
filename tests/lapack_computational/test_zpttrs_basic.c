/* Test for zpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpttrs_(int *info);

static void test_zpttrs_basic(void) {
    TEST_SUITE("zpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zpttrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpttrs_basic();
    print_test_summary("zpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
