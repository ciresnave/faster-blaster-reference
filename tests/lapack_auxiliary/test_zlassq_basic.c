/* Test for zlassq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);

static void test_zlassq_basic(void) {
    TEST_SUITE("zlassq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex x[1] = {0.0};
    int incx = 0;
    double scale[1] = {0.0};
    double sumsq[1] = {0.0};
        zlassq_(&n, x, &incx, scale, sumsq);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlassq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlassq_basic();
    print_test_summary("zlassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
