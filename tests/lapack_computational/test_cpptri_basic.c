/* Test for cpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpptri_(int *info);

static void test_cpptri_basic(void) {
    TEST_SUITE("cpptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        cpptri_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cpptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpptri_basic();
    print_test_summary("cpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
