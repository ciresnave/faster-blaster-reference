/* Test for dhetd2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dhetd2_(int *n, int *info);

static void test_dhetd2_basic(void) {
    TEST_SUITE("dhetd2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        dhetd2_(&n, &info);
    ASSERT_TRUE(info == 0, "dhetd2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dhetd2_basic();
    print_test_summary("dhetd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
