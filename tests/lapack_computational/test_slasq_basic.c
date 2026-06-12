/* Test for slasq_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq_(int *n, int *info);

static void test_slasq_basic(void) {
    TEST_SUITE("slasq_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        slasq_(&n, &info);

        ASSERT_EQ_INT(-7, n, "slasq_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "slasq_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_slasq_basic();
    print_test_summary("slasq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
