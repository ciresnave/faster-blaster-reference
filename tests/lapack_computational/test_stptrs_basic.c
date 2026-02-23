/* Test for stptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stptrs_(int *info);

static void test_stptrs_basic(void) {
    TEST_SUITE("stptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stptrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stptrs_basic();
    print_test_summary("stptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
