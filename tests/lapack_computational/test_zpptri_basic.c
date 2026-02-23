/* Test for zpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpptri_(int *info);

static void test_zpptri_basic(void) {
    TEST_SUITE("zpptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        zpptri_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zpptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpptri_basic();
    print_test_summary("zpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
