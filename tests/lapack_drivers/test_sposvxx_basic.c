/* Test for sposvxx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sposvxx_(int *n, int *info);

static void test_sposvxx_basic(void) {
    TEST_SUITE("sposvxx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int info = 0;
        sposvxx_(&n, &info);
    ASSERT_TRUE(info == 0, "sposvxx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sposvxx_basic();
    print_test_summary("sposvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
