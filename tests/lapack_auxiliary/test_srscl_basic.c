/* Test for srscl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void srscl_(int *n, float *alpha, float *x, int *incx);

static void test_srscl_basic(void) {
    TEST_SUITE("srscl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float alpha[1] = {0.0f};
    float x[1] = {0.0f};
    int incx = 0;
        srscl_(&n, alpha, x, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "srscl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_srscl_basic();
    print_test_summary("srscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
