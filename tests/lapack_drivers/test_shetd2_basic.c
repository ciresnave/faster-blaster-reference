/* Test for shetd2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void shetd2_(int *n, int *info);

static void test_shetd2_basic(void) {
    TEST_SUITE("shetd2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        shetd2_(&n, &info);
    ASSERT_TRUE(info == 0, "shetd2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_shetd2_basic();
    print_test_summary("shetd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
