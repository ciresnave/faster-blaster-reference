/* Test for dsysvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsysvxx_(int *n, int *info);

static void test_dsysvxx_basic(void) {
    TEST_SUITE("dsysvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        dsysvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "dsysvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsysvxx_basic();
    print_test_summary("dsysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
