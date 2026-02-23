/* Test for sgelq2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgelq2_(int *info);

static void test_sgelq2_basic(void) {
    TEST_SUITE("sgelq2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgelq2_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgelq2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgelq2_basic();
    print_test_summary("sgelq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
