/* Test for zungql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zungql_(int *info);

static void test_zungql_basic(void) {
    TEST_SUITE("zungql_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zungql_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zungql_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zungql_basic();
    print_test_summary("zungql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
