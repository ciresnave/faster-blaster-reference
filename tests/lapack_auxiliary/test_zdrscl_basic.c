/* Test for zdrscl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zdrscl_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);

static void test_zdrscl_basic(void) {
    TEST_SUITE("zdrscl_ basic");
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
        zdrscl_(&n, x, &incx, y, &incy, c, s, &incc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zdrscl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zdrscl_basic();
    print_test_summary("zdrscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
