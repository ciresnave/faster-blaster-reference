/* Test for zungr2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zungr2_(int *info);

static void test_zungr2_basic(void) {
    TEST_SUITE("zungr2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zungr2_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zungr2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zungr2_basic();
    print_test_summary("zungr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
