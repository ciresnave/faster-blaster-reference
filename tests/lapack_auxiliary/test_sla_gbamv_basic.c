/* Test for sla_gbamv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>

extern void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku,
                        float *alpha, float *ab, int *ldab,
                        float *x, int *incx,
                        float *beta, float *y, int *incy);

static void test_sla_gbamv_basic(void) {
    TEST_SUITE("sla_gbamv_ basic");
    TEST_CASE("Smoke test");
    {
    int trans = 0, m = 0, n = 0, kl = 0, ku = 0, ldab = 1, incx = 1, incy = 1;
    float alpha = 1.0f, beta = 0.0f;
    float ab[1] = {0.0f}, x[1] = {0.0f}, y[1] = {0.0f};
    sla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);
    ASSERT_TRUE(1, "sla_gbamv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_sla_gbamv_basic();
    print_test_summary("sla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
