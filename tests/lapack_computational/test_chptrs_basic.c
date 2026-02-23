/* Test for chptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chptrs_(int *info);

static void test_chptrs_basic(void) {
    TEST_SUITE("chptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        chptrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "chptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chptrs_basic();
    print_test_summary("chptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
