/* Test for cgesvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgesvxx_(int *n, int *info);

static void test_cgesvxx_basic(void) {
    TEST_SUITE("cgesvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cgesvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "cgesvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgesvxx_basic();
    print_test_summary("cgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
