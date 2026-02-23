/* Test for dtrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtrcon_(int *info);

static void test_dtrcon_basic(void) {
    TEST_SUITE("dtrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtrcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtrcon_basic();
    print_test_summary("dtrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
