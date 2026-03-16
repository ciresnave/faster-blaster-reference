/* Test for dlasq1_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq1_(int *n, double *d, double *e, double *work, int *info);

static void test_dlasq1_basic(void) {
    TEST_SUITE("dlasq1_ basic");
    TEST_CASE("Input validation (fails if stub)");
    {
        int n = -1, info = 0;
        double d[1] = {0}, e[1] = {0}, work[4] = {0, 0, 0, 0};
        dlasq1_(&n, d, e, work, &info);
        ASSERT_TRUE(info < 0, "dlasq1_ validates negative n (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dlasq1_basic();
    print_test_summary("dlasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
