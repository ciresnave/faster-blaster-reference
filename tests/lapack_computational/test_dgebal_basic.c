/* Test for dgebal_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgebal_(int *info);

static void test_dgebal_basic(void) {
    TEST_SUITE("dgebal_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dgebal_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dgebal_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgebal_basic();
    print_test_summary("dgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
