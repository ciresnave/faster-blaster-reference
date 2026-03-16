/* Test for slasq2_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq2_(int *n, float *z, int *info);

static void test_slasq2_basic(void) {
    TEST_SUITE("slasq2_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, info = 0;
        float z[4] = {0, 0, 0, 0};
        slasq2_(&n, z, &info);
        ASSERT_TRUE(info < 0, "slasq2_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_slasq2_basic();
    print_test_summary("slasq2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
