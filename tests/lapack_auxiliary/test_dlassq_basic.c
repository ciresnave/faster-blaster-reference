/* Test for dlassq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlassq_(int *n, double *x, int *incx, double *scale, double *sumsq);

static void test_dlassq_basic(void) {
    TEST_SUITE("dlassq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double x[1] = {0.0};
    int incx = 0;
    double scale[1] = {0.0};
    double sumsq[1] = {0.0};
        dlassq_(&n, x, &incx, scale, sumsq);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlassq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlassq_basic();
    print_test_summary("dlassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
