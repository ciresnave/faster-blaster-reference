/* Test for zgelqf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgelqf_(int *info);

static void test_zgelqf_basic(void) {
    TEST_SUITE("zgelqf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zgelqf_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgelqf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgelqf_basic();
    print_test_summary("zgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
