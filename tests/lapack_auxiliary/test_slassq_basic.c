/* Test for slassq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq);

static void test_slassq_basic(void) {
    TEST_SUITE("slassq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float x[1] = {0.0f};
    int incx = 0;
    float scale[1] = {0.0f};
    float sumsq[1] = {0.0f};
        slassq_(&n, x, &incx, scale, sumsq);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slassq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slassq_basic();
    print_test_summary("slassq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
