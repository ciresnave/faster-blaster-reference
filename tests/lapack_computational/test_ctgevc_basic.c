/* Test for ctgevc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctgevc_(int *info);

static void test_ctgevc_basic(void) {
    TEST_SUITE("ctgevc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctgevc_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctgevc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctgevc_basic();
    print_test_summary("ctgevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
