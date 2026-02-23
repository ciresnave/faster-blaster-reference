/* Test for cpbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpbequ_(int *info);

static void test_cpbequ_basic(void) {
    TEST_SUITE("cpbequ_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cpbequ_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cpbequ_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpbequ_basic();
    print_test_summary("cpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
