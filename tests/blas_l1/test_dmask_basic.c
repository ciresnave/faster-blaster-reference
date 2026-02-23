/* Individual test for dmask_ */
#include "../test_common.h"
#include <stdio.h>

extern void dmask_(const int *n, const double *x, const int *incx, const int *mask, double *y, const int *incy);

static void test_dmask_basic(void) {
    TEST_CASE("dmask: n=4, mask=[1,0,1,0]");
    {
        int n = 4, incx = 1, incy = 1;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        int mask[4] = {1, 0, 1, 0};
        double y[4] = {0.0, 0.0, 0.0, 0.0};
        double expected[4] = {1.0, 0.0, 3.0, 0.0};
        dmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1e-10), "dmask alternating mask mismatch");
    }

    TEST_CASE("dmask: all masked in");
    {
        int n = 3, incx = 1, incy = 1;
        double x[3] = {5.0, 6.0, 7.0};
        int mask[3] = {1, 1, 1};
        double y[3] = {0.0, 0.0, 0.0};
        double expected[3] = {5.0, 6.0, 7.0};
        dmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1e-10), "dmask all-ones mask mismatch");
    }

    TEST_CASE("dmask: all masked out");
    {
        int n = 3, incx = 1, incy = 1;
        double x[3] = {5.0, 6.0, 7.0};
        int mask[3] = {0, 0, 0};
        double y[3] = {9.0, 9.0, 9.0};
        double expected[3] = {9.0, 9.0, 9.0};
        dmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1e-10), "dmask all-zeros mask should not touch y");
    }
}

int main(void) {
    test_dmask_basic();
    print_test_summary("dmask_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
