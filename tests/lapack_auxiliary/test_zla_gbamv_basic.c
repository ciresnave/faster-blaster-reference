/* Test for zla_gbamv_ - smoke test */
#include "../test_common.h"
#include <stdio.h>

extern void zla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku,
                        double *alpha, double _Complex *ab, int *ldab,
                        double _Complex *x, int *incx,
                        double *beta, double *y, int *incy);

static void test_zla_gbamv_basic(void) {
    TEST_SUITE("zla_gbamv_ basic");
    TEST_CASE("Smoke test");
    {
    int trans = 0, m = 0, n = 0, kl = 0, ku = 0, ldab = 1, incx = 1, incy = 1;
    double alpha = 1.0, beta = 0.0;
    double _Complex ab[1] = {0.0};
    double _Complex x[1] = {0.0};
    double y[1] = {0.0};
    zla_gbamv_(&trans, &m, &n, &kl, &ku, &alpha, ab, &ldab, x, &incx, &beta, y, &incy);
    ASSERT_TRUE(1, "zla_gbamv_ smoke test");
    }
}

int main(void) {
    srand(42);
    test_zla_gbamv_basic();
    print_test_summary("zla_gbamv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
