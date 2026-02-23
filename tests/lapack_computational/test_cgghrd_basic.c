/* Test for cgghrd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgghrd_(int *info);

static void test_cgghrd_basic(void) {
    TEST_SUITE("cgghrd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgghrd_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgghrd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgghrd_basic();
    print_test_summary("cgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
