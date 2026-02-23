/* Test for zsygvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsygvx_(int *n, int *info);

static void test_zsygvx_basic(void) {
    TEST_SUITE("zsygvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zsygvx_(&n, &info);
    ASSERT_TRUE(info == 0, "zsygvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsygvx_basic();
    print_test_summary("zsygvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
