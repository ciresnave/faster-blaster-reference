/* Test for classq_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void classq_(int *n, float _Complex *x, int *incx, float *scale, float *sumsq);

static void test_classq_basic(void) {
    TEST_SUITE("classq_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex x[1] = {0.0f};
    int incx = 0;
    float scale[1] = {0.0f};
    float sumsq[1] = {0.0f};
        classq_(&n, x, &incx, scale, sumsq);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "classq_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_classq_basic();
    print_test_summary("classq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
