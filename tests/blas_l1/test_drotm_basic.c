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

    {
        TEST_CASE("drotm: flag=0 applies stored off-diagonal terms");
        int n = 1;
        int incx = 1;
        int incy = 1;
        double param[5] = {0.0, 0.0, -1.0, 2.0, 0.0};
        double dx[1] = {1.0};
        double dy[1] = {3.0};

        drotm_(&n, dx, &incx, dy, &incy, param);
        ASSERT_EQ_DBL(dx[0], 7.0, 1e-12, "dx[0] == 7 after drotm flag=0");
        ASSERT_EQ_DBL(dy[0], 2.0, 1e-12, "dy[0] == 2 after drotm flag=0");
    }

    {
        TEST_CASE("drotm: zero length quick return preserves IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double param[5] = {0.0, 0.0, -1.0, 2.0, 0.0};
        double dx[2] = {NAN, -0.0};
        double dy[2] = {INFINITY, -INFINITY};
        double expx[2] = {NAN, -0.0};
        double expy[2] = {INFINITY, -INFINITY};

        drotm_(&n, dx, &incx, dy, &incy, param);
        ASSERT_TRUE(compare_double_array_ieee(dx, expx, 2, 0.0), "drotm zero length leaves x unchanged");
        ASSERT_TRUE(compare_double_array_ieee(dy, expy, 2, 0.0), "drotm zero length leaves y unchanged");
    }

    {
        TEST_CASE("drotm: negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double param[5] = {0.0, 0.0, -1.0, 2.0, 0.0};
        double dx[3] = {1.0, 99.0, 2.0};
        double dy[3] = {3.0, 77.0, 4.0};
        double expx[3] = {7.0, 99.0, 10.0};
        double expy[3] = {2.0, 77.0, 2.0};

        drotm_(&n, dx, &incx, dy, &incy, param);
        ASSERT_TRUE(compare_double_array(dx, expx, 3, 1e-12), "drotm negative stride transforms reversed x window");
        ASSERT_TRUE(compare_double_array(dy, expy, 3, 1e-12), "drotm negative stride transforms reversed y window");
    }

    {
        TEST_CASE("drotm: offset subset uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        double param[5] = {1.0, 2.0, 0.0, 0.0, 3.0};
        double dx[7] = {50.0, 1.0, 40.0, 2.0, 30.0, 3.0, 20.0};
        double dy[7] = {60.0, 4.0, 70.0, 5.0, 80.0, 6.0, 90.0};
        double expx[7] = {50.0, 6.0, 40.0, 9.0, 30.0, 12.0, 20.0};
        double expy[7] = {60.0, 11.0, 70.0, 13.0, 80.0, 15.0, 90.0};

        drotm_(&n, &dx[1], &incx, &dy[1], &incy, param);
        ASSERT_TRUE(compare_double_array(dx, expx, 7, 1e-12), "drotm offset subset transforms only embedded x window");
        ASSERT_TRUE(compare_double_array(dy, expy, 7, 1e-12), "drotm offset subset transforms only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_drotm_basic();
    print_test_summary("drotm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
