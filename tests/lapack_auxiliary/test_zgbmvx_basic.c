/* Test for zgbmvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x, int *incx, float *beta, float *y, int *incy);

static void test_zgbmvx_basic(void) {
    TEST_SUITE("zgbmvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int m = 0;
    int n = 0;
    int kl = 0;
    int ku = 0;
    float alpha[1] = {0.0f};
    float ab[1] = {0.0f};
    int ldab = 0;
    float x[1] = {0.0f};
    int incx = 0;
    float beta[1] = {0.0f};
    float y[1] = {0.0f};
    int incy = 0;
        zgbmvx_(&trans, &m, &n, &kl, &ku, alpha, ab, &ldab, x, &incx, beta, y, &incy);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zgbmvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgbmvx_basic();
    print_test_summary("zgbmvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
