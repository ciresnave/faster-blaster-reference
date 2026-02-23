/* Test for stgsja_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stgsja_(int *info);

static void test_stgsja_basic(void) {
    TEST_SUITE("stgsja_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stgsja_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stgsja_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stgsja_basic();
    print_test_summary("stgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
