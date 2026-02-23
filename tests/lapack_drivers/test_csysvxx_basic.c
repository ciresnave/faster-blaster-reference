/* Test for csysvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csysvxx_(int *n, int *info);

static void test_csysvxx_basic(void) {
    TEST_SUITE("csysvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        csysvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "csysvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csysvxx_basic();
    print_test_summary("csysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
