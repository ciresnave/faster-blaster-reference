/* Test for dlasq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq2_(int *n, double *z, int *info);

static void test_dlasq2_basic(void) {
    TEST_SUITE("dlasq2_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, info = 0;
        double z[4] = {0, 0, 0, 0};
        dlasq2_(&n, z, &info);
        ASSERT_TRUE(info < 0, "dlasq2_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dlasq2_basic();
    print_test_summary("dlasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
