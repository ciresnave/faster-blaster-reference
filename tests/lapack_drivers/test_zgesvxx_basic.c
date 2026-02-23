/* Test for zgesvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgesvxx_(int *n, int *info);

static void test_zgesvxx_basic(void) {
    TEST_SUITE("zgesvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        zgesvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "zgesvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgesvxx_basic();
    print_test_summary("zgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
