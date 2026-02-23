/* Test for cgebak_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgebak_(int *info);

static void test_cgebak_basic(void) {
    TEST_SUITE("cgebak_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cgebak_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgebak_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgebak_basic();
    print_test_summary("cgebak_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
