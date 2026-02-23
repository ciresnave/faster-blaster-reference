/* Test for zlacon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlacon_(int *n, double *v, double *x, double *est, int *kase);

static void test_zlacon_basic(void) {
    TEST_SUITE("zlacon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double v[1] = {0.0};
    double x[1] = {0.0};
    double est[1] = {0.0};
    int kase = 0;
        zlacon_(&n, v, x, est, &kase);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlacon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlacon_basic();
    print_test_summary("zlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
