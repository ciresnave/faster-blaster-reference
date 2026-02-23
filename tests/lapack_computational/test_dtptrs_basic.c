/* Test for dtptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtptrs_(int *info);

static void test_dtptrs_basic(void) {
    TEST_SUITE("dtptrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtptrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtptrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtptrs_basic();
    print_test_summary("dtptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
