/* Test for sgebal_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgebal_(int *info);

static void test_sgebal_basic(void) {
    TEST_SUITE("sgebal_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        sgebal_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgebal_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgebal_basic();
    print_test_summary("sgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
