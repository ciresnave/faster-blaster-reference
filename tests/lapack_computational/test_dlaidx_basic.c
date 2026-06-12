/* Test for dlaidx_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlaidx_(int *n, int *info);

static void test_dlaidx_basic(void) {
    TEST_SUITE("dlaidx_ basic");

    TEST_CASE("current implementation is a no-op for caller-owned state");
    {
        int n = -7;
        int info = 42;

        dlaidx_(&n, &info);

        ASSERT_EQ_INT(-7, n, "dlaidx_ leaves n unchanged");
        ASSERT_EQ_INT(42, info, "dlaidx_ leaves info unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlaidx_basic();
    print_test_summary("dlaidx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
