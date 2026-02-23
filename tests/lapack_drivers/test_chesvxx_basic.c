/* Test for chesvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chesvxx_(int *n, int *info);

static void test_chesvxx_basic(void) {
    TEST_SUITE("chesvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        chesvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "chesvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chesvxx_basic();
    print_test_summary("chesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
