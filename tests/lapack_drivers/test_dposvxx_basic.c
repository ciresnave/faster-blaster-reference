/* Test for dposvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dposvxx_(int *n, int *info);

static void test_dposvxx_basic(void) {
    TEST_SUITE("dposvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        dposvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "dposvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dposvxx_basic();
    print_test_summary("dposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
