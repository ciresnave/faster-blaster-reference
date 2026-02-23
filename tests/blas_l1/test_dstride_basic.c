/* Individual test for dstride_ */
#include "../test_common.h"
#include <stdio.h>

extern void dstride_(const int *n, const double *alpha, const double *x, const int *incx, double *y, const int *incy,
                     const int *stride);

static void test_dstride_basic(void) {
    TEST_CASE("dstride: n=2, alpha=1.0, stride=2 -> y=[6,8,10,12]");
    {
        int n = 2, incx = 1, incy = 1, stride = 2;
        double alpha = 1.0;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double y[4] = {5.0, 6.0, 7.0, 8.0};
        double expected[4] = {6.0, 8.0, 10.0, 12.0};
        dstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1e-10), "dstride stride=2 result mismatch");
    }

    TEST_CASE("dstride: n=3, alpha=2.0, stride=1");
    {
        int n = 3, incx = 1, incy = 1, stride = 1;
        double alpha = 2.0;
        double x[3] = {1.0, 2.0, 3.0};
        double y[3] = {0.0, 0.0, 0.0};
        double expected[3] = {2.0, 4.0, 6.0};
        dstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_double_array(y, expected, 3, 1e-10), "dstride stride=1 result mismatch");
    }

    TEST_CASE("dstride: n=2, alpha=0.0, stride=2 -> y unchanged");
    {
        int n = 2, incx = 1, incy = 1, stride = 2;
        double alpha = 0.0;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double y[4] = {5.0, 6.0, 7.0, 8.0};
        double expected[4] = {5.0, 6.0, 7.0, 8.0};
        dstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1e-10), "dstride alpha=0 y unchanged");
    }
}

int main(void) {
    test_dstride_basic();
    print_test_summary("dstride_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
