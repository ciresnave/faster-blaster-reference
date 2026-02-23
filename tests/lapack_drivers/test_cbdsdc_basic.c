/* Test for cbdsdc_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cbdsdc_(int *n, int *info);

static void test_cbdsdc_basic(void) {
    TEST_SUITE("cbdsdc_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        cbdsdc_(&n, &info);
    ASSERT_TRUE(info == 0, "cbdsdc_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cbdsdc_basic();
    print_test_summary("cbdsdc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
