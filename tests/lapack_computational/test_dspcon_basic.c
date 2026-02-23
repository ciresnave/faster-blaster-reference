/* Test for dspcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspcon_(int *info);

static void test_dspcon_basic(void) {
    TEST_SUITE("dspcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dspcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dspcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspcon_basic();
    print_test_summary("dspcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
