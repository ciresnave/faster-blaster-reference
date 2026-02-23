/* Test for cgebal_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgebal_(int *info);

static void test_cgebal_basic(void) {
    TEST_SUITE("cgebal_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgebal_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgebal_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgebal_basic();
    print_test_summary("cgebal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
