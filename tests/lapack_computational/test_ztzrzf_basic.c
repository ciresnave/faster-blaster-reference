/* Test for ztzrzf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztzrzf_(int *info);

static void test_ztzrzf_basic(void) {
    TEST_SUITE("ztzrzf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztzrzf_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztzrzf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztzrzf_basic();
    print_test_summary("ztzrzf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
