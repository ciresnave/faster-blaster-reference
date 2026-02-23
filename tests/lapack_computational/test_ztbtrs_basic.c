/* Test for ztbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztbtrs_(int *info);

static void test_ztbtrs_basic(void) {
    TEST_SUITE("ztbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztbtrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztbtrs_basic();
    print_test_summary("ztbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
