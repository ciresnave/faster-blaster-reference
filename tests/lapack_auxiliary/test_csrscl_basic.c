/* Test for csrscl_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void csrscl_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);

static void test_csrscl_basic(void) {
    TEST_SUITE("csrscl_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float x[1] = {0.0f};
    int incx = 0;
    float y[1] = {0.0f};
    int incy = 0;
    float c[1] = {0.0f};
    float s[1] = {0.0f};
    int incc = 0;
        csrscl_(&n, x, &incx, y, &incy, c, s, &incc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "csrscl_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_csrscl_basic();
    print_test_summary("csrscl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
