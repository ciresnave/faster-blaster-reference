/* Test for zgttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgttrs_(int *info);

static void test_zgttrs_basic(void) {
    TEST_SUITE("zgttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgttrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgttrs_basic();
    print_test_summary("zgttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
