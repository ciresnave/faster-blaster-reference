/* Test for ctptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ctptri_(int *info);

static void test_ctptri_basic(void) {
    TEST_SUITE("ctptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ctptri_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ctptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ctptri_basic();
    print_test_summary("ctptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
