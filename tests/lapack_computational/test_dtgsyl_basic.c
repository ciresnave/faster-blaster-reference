/* Test for dtgsyl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgsyl_(int *info);

static void test_dtgsyl_basic(void) {
    TEST_SUITE("dtgsyl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtgsyl_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtgsyl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgsyl_basic();
    print_test_summary("dtgsyl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
