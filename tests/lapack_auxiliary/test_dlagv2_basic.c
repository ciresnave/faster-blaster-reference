/* Test for dlagv2_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlagv2_(int *n, double *x, double *y, double *z, int *info);

static void test_dlagv2_basic(void) {
    TEST_SUITE("dlagv2_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double x[1] = {0.0};
    double y[1] = {0.0};
    double z[1] = {0.0};
    int info = 0;
        dlagv2_(&n, x, y, z, &info);
    ASSERT_TRUE(info == 0, "dlagv2_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlagv2_basic();
    print_test_summary("dlagv2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
