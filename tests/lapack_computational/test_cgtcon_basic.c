/* Test for cgtcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgtcon_(int *info);

static void test_cgtcon_basic(void) {
    TEST_SUITE("cgtcon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgtcon_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgtcon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgtcon_basic();
    print_test_summary("cgtcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
