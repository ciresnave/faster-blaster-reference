/* Test for zsygvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsygvd_(int *n, int *info);

static void test_zsygvd_basic(void) {
    TEST_SUITE("zsygvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zsygvd_(&n, &info);
    ASSERT_TRUE(info == 0, "zsygvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsygvd_basic();
    print_test_summary("zsygvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
