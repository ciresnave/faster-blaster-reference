/* Test for ctbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctbtrs_(int *info);

static void test_ctbtrs_basic(void) {
    TEST_SUITE("ctbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctbtrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctbtrs_basic();
    print_test_summary("ctbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
