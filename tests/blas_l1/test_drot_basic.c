/* Individual test for drot_ (double float Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void drot_(int *n, double *dx, int *incx, double *dy, int *incy, double *c, double *s);

static void test_drot_basic(void) {
    TEST_SUITE("drot_ basic");

    {
        TEST_CASE("drot: x=[1,0], y=[0,1], c=0.6, s=0.8 -> x'=[0.6,0.8], y'=[-0.8,0.6]");
        int n = 2, incx = 1, incy = 1;
        double dx[2] = {1.0, 0.0};
        double dy[2] = {0.0, 1.0};
        double c = 0.6, s = 0.8;
        drot_(&n, dx, &incx, dy, &incy, &c, &s);
        double expx[2] = {0.6, 0.8};
        double expy[2] = {-0.8, 0.6};
        ASSERT_TRUE(compare_double_array(dx, expx, 2, 1e-12), "x' after Givens rotation");
        ASSERT_TRUE(compare_double_array(dy, expy, 2, 1e-12), "y' after Givens rotation");
    }

    {
        TEST_CASE("drot: identity rotation c=1, s=0 leaves x, y unchanged");
        int n = 2, incx = 1, incy = 1;
        double dx[2] = {3.0, 4.0};
        double dy[2] = {5.0, 6.0};
        double c = 1.0, s = 0.0;
        double expx[2] = {3.0, 4.0};
        double expy[2] = {5.0, 6.0};
        drot_(&n, dx, &incx, dy, &incy, &c, &s);
        ASSERT_TRUE(compare_double_array(dx, expx, 2, 1e-12), "x unchanged after identity rotation");
        ASSERT_TRUE(compare_double_array(dy, expy, 2, 1e-12), "y unchanged after identity rotation");
    }
}

int main(void) {
    srand(42);
    test_drot_basic();
    print_test_summary("drot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
