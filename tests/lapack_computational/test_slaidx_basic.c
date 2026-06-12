/* Test for slaidx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slaidx_(int *n, int *info);

static void test_slaidx_basic(void) {
    TEST_SUITE("slaidx_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        slaidx_(&n, &info);

        ASSERT_EQ_INT(-7, n, "slaidx_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "slaidx_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_slaidx_basic();
    print_test_summary("slaidx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
