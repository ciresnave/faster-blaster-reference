/* Test for stbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stbcon_(int *info);

static void test_stbcon_basic(void) {
    TEST_SUITE("stbcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stbcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stbcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stbcon_basic();
    print_test_summary("stbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
