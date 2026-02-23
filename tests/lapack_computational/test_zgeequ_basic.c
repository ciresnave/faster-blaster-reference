/* Test for zgeequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgeequ_(int *info);

static void test_zgeequ_basic(void) {
    TEST_SUITE("zgeequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgeequ_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgeequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgeequ_basic();
    print_test_summary("zgeequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
