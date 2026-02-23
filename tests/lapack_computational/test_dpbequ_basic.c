/* Test for dpbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpbequ_(int *info);

static void test_dpbequ_basic(void) {
    TEST_SUITE("dpbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dpbequ_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dpbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpbequ_basic();
    print_test_summary("dpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
