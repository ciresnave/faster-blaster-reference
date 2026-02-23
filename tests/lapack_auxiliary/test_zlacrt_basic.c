/* Test for zlacrt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlacrt_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy);

static void test_zlacrt_basic(void) {
    TEST_SUITE("zlacrt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    int incx = 0;
    double _Complex y[1] = {0.0};
    int incy = 0;
        zlacrt_(&n, x, &incx, y, &incy);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlacrt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlacrt_basic();
    print_test_summary("zlacrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
