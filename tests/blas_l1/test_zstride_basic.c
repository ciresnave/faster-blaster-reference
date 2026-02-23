/* Individual test for zstride_ */
#include "../test_common.h"
#include <stdio.h>

extern void zstride_(const int *n, const double _Complex *alpha, const double _Complex *x, const int *incx,
                     double _Complex *y, const int *incy, const int *stride);

static void test_zstride_basic(void) {
    TEST_CASE("zstride: n=1, stride=2, alpha=1+0i");
    {
        int n = 1, incx = 1, incy = 1, stride = 2;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I};
        double _Complex y[2] = {3.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        zstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabs(y[0] - (4.0 + 1.0 * _Complex_I)) < 1e-10, "zstride stride=2 y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - (6.0 + 2.0 * _Complex_I)) < 1e-10, "zstride stride=2 y[1] mismatch");
    }

    TEST_CASE("zstride: n=2, stride=1, alpha=1+0i");
    {
        int n = 2, incx = 1, incy = 1, stride = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I};
        double _Complex y[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        zstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabs(y[0] - (1.0 + 0.0 * _Complex_I)) < 1e-10, "zstride stride=1 y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - (0.0 + 1.0 * _Complex_I)) < 1e-10, "zstride stride=1 y[1] mismatch");
    }

    TEST_CASE("zstride: alpha=0+0i -> y unchanged");
    {
        int n = 2, incx = 1, incy = 1, stride = 1;
        double _Complex alpha = 0.0 + 0.0 * _Complex_I;
        double _Complex x[2] = {5.0 + 5.0 * _Complex_I, 6.0 + 6.0 * _Complex_I};
        double _Complex y[2] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        zstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabs(y[0] - (1.0 + 0.0 * _Complex_I)) < 1e-10, "zstride alpha=0 y[0] unchanged");
        ASSERT_TRUE(cabs(y[1] - (2.0 + 0.0 * _Complex_I)) < 1e-10, "zstride alpha=0 y[1] unchanged");
    }
}

int main(void) {
    test_zstride_basic();
    print_test_summary("zstride_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
