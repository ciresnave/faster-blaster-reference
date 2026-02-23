/* Test for dsterf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsterf_(const int *n, double *d, double *e, int *info);

static void test_dsterf_basic(void) {
    TEST_SUITE("dsterf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double d[1] = {0.0};
    double e[1] = {0.0};
    int info = 0;
        dsterf_(&n, d, e, &info);
    ASSERT_TRUE(info == 0, "dsterf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsterf_basic();
    print_test_summary("dsterf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
