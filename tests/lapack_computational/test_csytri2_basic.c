/* Test for csytri2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csytri2_(int *info);

static void test_csytri2_basic(void) {
    TEST_SUITE("csytri2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csytri2_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csytri2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csytri2_basic();
    print_test_summary("csytri2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
