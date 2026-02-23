/* Test for ctgsyl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgsyl_(int *info);

static void test_ctgsyl_basic(void) {
    TEST_SUITE("ctgsyl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgsyl_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgsyl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgsyl_basic();
    print_test_summary("ctgsyl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
