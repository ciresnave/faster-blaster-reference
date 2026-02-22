/* Individual test for daxpy_ (double-precision AXPY) */
#include "../test_common.h"
#include <stdio.h>

extern void daxpy_(int *n, double *da, double *dx, int *incx, double *dy, int *incy);

static void test_daxpy_basic(void) {
    TEST_SUITE("daxpy_ basic");

    TEST_CASE("y = 2*x + y, unit stride");
    {
        int n = 4, incx = 1, incy = 1;
        double alpha = 2.0;
        double x[] = {1.0, 2.0, 3.0, 4.0};
        double y[] = {5.0, 6.0, 7.0, 8.0};
        double expected[] = {7.0, 10.0, 13.0, 16.0};
        daxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "daxpy basic result");
    }

    TEST_CASE("negative alpha");
    {
        int n = 3, incx = 1, incy = 1;
        double alpha = -0.5;
        double x[] = {2.0, 4.0, 6.0};
        double y[] = {1.0, 2.0, 3.0};
        double expected[] = {0.0, 0.0, 0.0};
        daxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n, 1e-14), "daxpy negative alpha");
    }

    TEST_CASE("stride 2");
    {
        int n = 2, incx = 2, incy = 2;
        double alpha = 3.0;
        double x[] = {1.0, 0.0, 2.0, 0.0};
        double y[] = {10.0, 0.0, 20.0, 0.0};
        double expected[] = {13.0, 0.0, 26.0, 0.0};
        daxpy_(&n, &alpha, x, &incx, y, &incy);
        ASSERT_TRUE(compare_double_array(y, expected, n * 2, 1e-14), "daxpy stride 2");
    }
}

int main(void) {
    srand(42);
    test_daxpy_basic();
    print_test_summary("daxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
