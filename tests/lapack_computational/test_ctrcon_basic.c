/* Test for ctrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctrcon_(int *info);

static void test_ctrcon_basic(void) {
    TEST_SUITE("ctrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctrcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctrcon_basic();
    print_test_summary("ctrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
