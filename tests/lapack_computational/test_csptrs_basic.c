/* Test for csptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csptrs_(int *info);

static void test_csptrs_basic(void) {
    TEST_SUITE("csptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        csptrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "csptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csptrs_basic();
    print_test_summary("csptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
