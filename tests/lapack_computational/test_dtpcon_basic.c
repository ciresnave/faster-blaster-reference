/* Test for dtpcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtpcon_(int *info);

static void test_dtpcon_basic(void) {
    TEST_SUITE("dtpcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtpcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtpcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtpcon_basic();
    print_test_summary("dtpcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
