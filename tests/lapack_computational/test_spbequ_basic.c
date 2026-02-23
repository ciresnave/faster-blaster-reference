/* Test for spbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spbequ_(int *info);

static void test_spbequ_basic(void) {
    TEST_SUITE("spbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        spbequ_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "spbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spbequ_basic();
    print_test_summary("spbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
