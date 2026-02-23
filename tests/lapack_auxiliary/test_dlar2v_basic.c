/* Test for dlar2v_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);

static void test_dlar2v_basic(void) {
    TEST_SUITE("dlar2v_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double x[1] = {0.0};
    int incx = 0;
    double y[1] = {0.0};
    int incy = 0;
    double c[1] = {0.0};
    double s[1] = {0.0};
    int incc = 0;
        dlar2v_(&n, x, &incx, y, &incy, c, s, &incc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlar2v_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlar2v_basic();
    print_test_summary("dlar2v_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
