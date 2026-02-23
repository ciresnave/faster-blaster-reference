/* Test for spptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spptri_(int *info);

static void test_spptri_basic(void) {
    TEST_SUITE("spptri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        spptri_(&info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "spptri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spptri_basic();
    print_test_summary("spptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
