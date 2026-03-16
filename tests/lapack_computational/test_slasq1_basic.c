/* Test for slasq1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq1_(int *n, float *d, float *e, float *work, int *info);

static void test_slasq1_basic(void) {
    TEST_SUITE("slasq1_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, info = 0;
        float d[1] = {0}, e[1] = {0}, work[4] = {0, 0, 0, 0};
        slasq1_(&n, d, e, work, &info);
        ASSERT_TRUE(info < 0, "slasq1_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_slasq1_basic();
    print_test_summary("slasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
