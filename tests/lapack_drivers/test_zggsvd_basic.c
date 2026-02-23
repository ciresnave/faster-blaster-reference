/* Test for zggsvd_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zggsvd_(int *n, int *info);

static void test_zggsvd_basic(void) {
    TEST_SUITE("zggsvd_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zggsvd_(&n, &info);
    ASSERT_TRUE(info == 0, "zggsvd_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zggsvd_basic();
    print_test_summary("zggsvd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
