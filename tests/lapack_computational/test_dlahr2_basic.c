/* Test for dlahr2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlahr2_(int *n, int *info);

static void test_dlahr2_basic(void) {
    TEST_SUITE("dlahr2_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        dlahr2_(&n, &info);

        ASSERT_EQ_INT(-7, n, "dlahr2_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "dlahr2_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlahr2_basic();
    print_test_summary("dlahr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
