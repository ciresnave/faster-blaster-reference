/* Test for ssysvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssysvxx_(int *n, int *info);

static void test_ssysvxx_basic(void) {
    TEST_SUITE("ssysvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        ssysvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "ssysvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssysvxx_basic();
    print_test_summary("ssysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
