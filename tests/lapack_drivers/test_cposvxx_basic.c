/* Test for cposvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cposvxx_(int *n, int *info);

static void test_cposvxx_basic(void) {
    TEST_SUITE("cposvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cposvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "cposvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cposvxx_basic();
    print_test_summary("cposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
