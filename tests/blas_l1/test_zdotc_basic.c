/* Individual test for zdotc_ (double complex dot conjugate) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern double _Complex zdotc_(int *n, const double _Complex *zx, int *incx, const double _Complex *zy, int *incy);

static void test_zdotc_basic(void) {
    TEST_SUITE("zdotc_ basic");

    {
        TEST_CASE("zdotc: conj(1+0i)*(2+4i) = 1*(2+4i) = 2+4i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {1.0 + 0.0 * _Complex_I};
        double _Complex zy[1] = {2.0 + 4.0 * _Complex_I};
        double _Complex result = zdotc_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 2.0 + 4.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-12, "zdotc(1+0i, 2+4i) == 2+4i");
    }

    {
        TEST_CASE("zdotc: conj(0+1i)*(0+1i) = (0-1i)*(0+1i) = 1+0i");
        int n = 1, incx = 1, incy = 1;
        double _Complex zx[1] = {0.0 + 1.0 * _Complex_I};
        double _Complex zy[1] = {0.0 + 1.0 * _Complex_I};
        double _Complex result = zdotc_(&n, zx, &incx, zy, &incy);
        double _Complex expected = 1.0 + 0.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-12, "zdotc(0+1i, 0+1i) == 1+0i");
    }
}

int main(void) {
    srand(42);
    test_zdotc_basic();
    print_test_summary("zdotc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
