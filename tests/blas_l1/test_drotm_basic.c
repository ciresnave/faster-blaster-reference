/* Individual test for drotm_ (double float modified Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void drotm_(int *n, double *dx, int *incx, double *dy, int *incy, const double *param);

static void test_drotm_basic(void) {
    TEST_SUITE("drotm_ basic");

    {
        TEST_CASE("drotm: flag=-1 with identity H matrix -> x,y unchanged");
        int n = 2, incx = 1, incy = 1;
        /* param[0]=-1: full H used: H=[[h11,h12],[h21,h22]]=[[1,0],[0,1]] */
        double param[5] = {-1.0, 1.0, 0.0, 0.0, 1.0};
        double dx[2] = {1.0, 2.0};
        double dy[2] = {3.0, 4.0};
        double expx[2] = {1.0, 2.0};
        double expy[2] = {3.0, 4.0};
        drotm_(&n, dx, &incx, dy, &incy, param);
        ASSERT_TRUE(compare_double_array(dx, expx, 2, 1e-12), "dx unchanged with identity H");
        ASSERT_TRUE(compare_double_array(dy, expy, 2, 1e-12), "dy unchanged with identity H");
    }

    {
        TEST_CASE("drotm: flag=-2 (identity) -> x,y unchanged");
        int n = 2, incx = 1, incy = 1;
        double param[5] = {-2.0, 0.0, 0.0, 0.0, 0.0};
        double dx[2] = {5.0, 6.0};
        double dy[2] = {7.0, 8.0};
        double expx[2] = {5.0, 6.0};
        double expy[2] = {7.0, 8.0};
        drotm_(&n, dx, &incx, dy, &incy, param);
        ASSERT_TRUE(compare_double_array(dx, expx, 2, 1e-12), "dx unchanged with flag=-2");
        ASSERT_TRUE(compare_double_array(dy, expy, 2, 1e-12), "dy unchanged with flag=-2");
    }
}

int main(void) {
    srand(42);
    test_drotm_basic();
    print_test_summary("drotm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
