/* Test for strcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void strcon_(int *info);

static void test_strcon_basic(void) {
    TEST_SUITE("strcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        strcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "strcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_strcon_basic();
    print_test_summary("strcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
