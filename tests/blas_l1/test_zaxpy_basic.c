/* Individual test for zaxpy_ (double complex AXPY) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void zaxpy_(int *n, const double _Complex *za, const double _Complex *zx, int *incx, double _Complex *zy,
                   int *incy);

static void test_zaxpy_basic(void) {
    TEST_SUITE("zaxpy_ basic");

    {
        TEST_CASE("n=2, alpha=3+0i, x=[(1+2i),(3+4i)], y=[(0+0i),(0+0i)]");
        int n = 2, incx = 1, incy = 1;
        double _Complex alpha = 3.0 + 0.0 * _Complex_I;
        double _Complex zx[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double _Complex zy[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        double _Complex exp0 = 3.0 + 6.0 * _Complex_I;
        double _Complex exp1 = 9.0 + 12.0 * _Complex_I;
        ASSERT_TRUE(cabs(zy[0] - exp0) < 1e-12, "zy[0] == 3+6i");
        ASSERT_TRUE(cabs(zy[1] - exp1) < 1e-12, "zy[1] == 9+12i");
    }

    {
        TEST_CASE("n=1, alpha=1+0i, identity addition");
        int n = 1, incx = 1, incy = 1;
        double _Complex alpha = 1.0 + 0.0 * _Complex_I;
        double _Complex zx[1] = {2.0 + 3.0 * _Complex_I};
        double _Complex zy[1] = {1.0 + 1.0 * _Complex_I};
        zaxpy_(&n, &alpha, zx, &incx, zy, &incy);
        double _Complex expected = 3.0 + 4.0 * _Complex_I;
        ASSERT_TRUE(cabs(zy[0] - expected) < 1e-12, "zy[0] == 3+4i");
    }
}

int main(void) {
    srand(42);
    test_zaxpy_basic();
    print_test_summary("zaxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
