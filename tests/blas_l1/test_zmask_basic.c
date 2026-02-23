/* Individual test for zmask_ */
#include "../test_common.h"
#include <stdio.h>

extern void zmask_(const int *n, const double _Complex *x, const int *incx, const int *mask, double _Complex *y,
                   const int *incy);

static void test_zmask_basic(void) {
    TEST_CASE("zmask: n=4, mask=[1,0,1,0]");
    {
        int n = 4, incx = 1, incy = 1;
        double _Complex x[4] = {1.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I, 3.0 + 3.0 * _Complex_I,
                                4.0 + 4.0 * _Complex_I};
        int mask[4] = {1, 0, 1, 0};
        double _Complex y[4] = {0.0, 0.0, 0.0, 0.0};
        zmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabs(y[0] - (1.0 + 1.0 * _Complex_I)) < 1e-10, "zmask y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - (0.0 + 0.0 * _Complex_I)) < 1e-10, "zmask y[1] should be zero");
        ASSERT_TRUE(cabs(y[2] - (3.0 + 3.0 * _Complex_I)) < 1e-10, "zmask y[2] mismatch");
        ASSERT_TRUE(cabs(y[3] - (0.0 + 0.0 * _Complex_I)) < 1e-10, "zmask y[3] should be zero");
    }

    TEST_CASE("zmask: all masked out");
    {
        int n = 2, incx = 1, incy = 1;
        double _Complex x[2] = {5.0 + 5.0 * _Complex_I, 6.0 + 6.0 * _Complex_I};
        int mask[2] = {0, 0};
        double _Complex y[2] = {9.0 + 0.0 * _Complex_I, 9.0 + 0.0 * _Complex_I};
        zmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabs(y[0] - (9.0 + 0.0 * _Complex_I)) < 1e-10, "zmask all-zeros mask y[0] unchanged");
        ASSERT_TRUE(cabs(y[1] - (9.0 + 0.0 * _Complex_I)) < 1e-10, "zmask all-zeros mask y[1] unchanged");
    }

    TEST_CASE("zmask: all masked in");
    {
        int n = 2, incx = 1, incy = 1;
        double _Complex x[2] = {1.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        int mask[2] = {1, 1};
        double _Complex y[2] = {0.0, 0.0};
        zmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabs(y[0] - (1.0 + 2.0 * _Complex_I)) < 1e-10, "zmask all-ones y[0] mismatch");
        ASSERT_TRUE(cabs(y[1] - (3.0 + 4.0 * _Complex_I)) < 1e-10, "zmask all-ones y[1] mismatch");
    }
}

int main(void) {
    test_zmask_basic();
    print_test_summary("zmask_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
