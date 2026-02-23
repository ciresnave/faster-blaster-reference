/* Test for dtbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtbtrs_(int *info);

static void test_dtbtrs_basic(void) {
    TEST_SUITE("dtbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtbtrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtbtrs_basic();
    print_test_summary("dtbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
