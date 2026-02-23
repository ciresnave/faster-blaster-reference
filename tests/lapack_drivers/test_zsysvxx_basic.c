/* Test for zsysvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zsysvxx_(int *n, int *info);

static void test_zsysvxx_basic(void) {
    TEST_SUITE("zsysvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zsysvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "zsysvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zsysvxx_basic();
    print_test_summary("zsysvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
