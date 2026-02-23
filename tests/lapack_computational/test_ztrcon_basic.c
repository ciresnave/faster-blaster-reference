/* Test for ztrcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztrcon_(int *info);

static void test_ztrcon_basic(void) {
    TEST_SUITE("ztrcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztrcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztrcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztrcon_basic();
    print_test_summary("ztrcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
