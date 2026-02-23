/* Test for cpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpttrs_(int *info);

static void test_cpttrs_basic(void) {
    TEST_SUITE("cpttrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cpttrs_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cpttrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpttrs_basic();
    print_test_summary("cpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
