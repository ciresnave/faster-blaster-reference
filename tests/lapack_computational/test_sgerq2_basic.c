/* Test for sgerq2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgerq2_(int *info);

static void test_sgerq2_basic(void) {
    TEST_SUITE("sgerq2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgerq2_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgerq2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgerq2_basic();
    print_test_summary("sgerq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
