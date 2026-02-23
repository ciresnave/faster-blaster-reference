/* Test for zhesvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zhesvxx_(int *n, int *info);

static void test_zhesvxx_basic(void) {
    TEST_SUITE("zhesvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zhesvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "zhesvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zhesvxx_basic();
    print_test_summary("zhesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
