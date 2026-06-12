/* Test for dlasq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq_(int *n, int *info);

static void test_dlasq_basic(void) {
    TEST_SUITE("dlasq_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        dlasq_(&n, &info);

        ASSERT_EQ_INT(-7, n, "dlasq_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "dlasq_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlasq_basic();
    print_test_summary("dlasq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
