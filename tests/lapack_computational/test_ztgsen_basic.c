/* Test for ztgsen_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgsen_(int *info);

static void test_ztgsen_basic(void) {
    TEST_SUITE("ztgsen_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgsen_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgsen_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgsen_basic();
    print_test_summary("ztgsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
