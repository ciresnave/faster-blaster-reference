/* Test for zlargv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlargv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s, int *incc);

static void test_zlargv_basic(void) {
    TEST_SUITE("zlargv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    int incx = 0;
    double _Complex y[1] = {0.0};
    int incy = 0;
    double c[1] = {0.0};
    double _Complex s[1] = {0.0};
    int incc = 0;
        zlargv_(&n, x, &incx, y, &incy, c, s, &incc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlargv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlargv_basic();
    print_test_summary("zlargv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
