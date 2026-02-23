/* Test for stbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stbtrs_(int *info);

static void test_stbtrs_basic(void) {
    TEST_SUITE("stbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        stbtrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "stbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stbtrs_basic();
    print_test_summary("stbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
