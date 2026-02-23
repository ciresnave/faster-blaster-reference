/* Test for drscl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void drscl_(int *n, double *alpha, double *x, int *incx);

static void test_drscl_basic(void) {
    TEST_SUITE("drscl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double alpha[1] = {0.0};
    double x[1] = {0.0};
    int incx = 0;
        drscl_(&n, alpha, x, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "drscl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_drscl_basic();
    print_test_summary("drscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
