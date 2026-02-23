/* Test for dpttrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpttrf_(const int *n, double *d, double *e, int *info);

static void test_dpttrf_basic(void) {
    TEST_SUITE("dpttrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    int info = 0;
        dpttrf_(&n, d, e, &info);
    ASSERT_TRUE(info == 0, "dpttrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpttrf_basic();
    print_test_summary("dpttrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
