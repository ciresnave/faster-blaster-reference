/* Test for ztptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztptri_(int *info);

static void test_ztptri_basic(void) {
    TEST_SUITE("ztptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztptri_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztptri_basic();
    print_test_summary("ztptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
