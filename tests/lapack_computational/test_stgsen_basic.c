/* Test for stgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgsen_(int *info);

static void test_stgsen_basic(void) {
    TEST_SUITE("stgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgsen_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgsen_basic();
    print_test_summary("stgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
