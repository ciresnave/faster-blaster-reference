/* Test for cla_gbamv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>

extern void cla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku,
                        float *alpha, float _Complex *ab, int *ldab,
                        float _Complex *x, int *incx,
                        float *beta, float *y, int *incy);

static void test_cla_gbamv_basic(void) {
    TEST_SUITE("cla_gbamv_ basic");
    TEST_CASE("Smoke test");
    {
    int trans = 0, m = 0, n = 0, kl = 0, ku = 0, ldab = 1, incx = 1, incy = 1;
    float alpha = 1.0f, beta = 0.0f;
    float _Complex ab[1] = {0.0f};
    float _Complex x[1] = {0.0f};
    float y[1] = {0.0f};
    cla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);
    ASSERT_TRUE(1, "cla_gbamv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_cla_gbamv_basic();
    print_test_summary("cla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
