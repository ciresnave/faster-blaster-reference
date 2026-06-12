/* Test for slahr2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slahr2_(int *n, int *info);

static void test_slahr2_basic(void) {
    TEST_SUITE("slahr2_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        slahr2_(&n, &info);

        ASSERT_EQ_INT(-7, n, "slahr2_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "slahr2_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_slahr2_basic();
    print_test_summary("slahr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
