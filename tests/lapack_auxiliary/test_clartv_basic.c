/* Test for clartv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s, int *incc);

static void test_clartv_basic(void) {
    TEST_SUITE("clartv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex x[1] = {0.0f};
    int incx = 0;
    float _Complex y[1] = {0.0f};
    int incy = 0;
    float c[1] = {0.0f};
    float _Complex s[1] = {0.0f};
    int incc = 0;
        clartv_(&n, x, &incx, y, &incy, c, s, &incc);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clartv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clartv_basic();
    print_test_summary("clartv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
