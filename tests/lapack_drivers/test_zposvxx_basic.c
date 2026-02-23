/* Test for zposvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zposvxx_(int *n, int *info);

static void test_zposvxx_basic(void) {
    TEST_SUITE("zposvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zposvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "zposvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zposvxx_basic();
    print_test_summary("zposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
