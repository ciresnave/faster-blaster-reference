/* Test for dlacon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlacon_(int *n, double *v, double *x, double *est, int *kase);

static void test_dlacon_basic(void) {
    TEST_SUITE("dlacon_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double v[1] = {0.0};
    double x[1] = {0.0};
    double est[1] = {0.0};
    int kase = 0;
        dlacon_(&n, v, x, est, &kase);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlacon_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlacon_basic();
    print_test_summary("dlacon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
