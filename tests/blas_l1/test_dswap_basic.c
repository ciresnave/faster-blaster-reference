/* Individual test for dswap_ (double float swap) */
#include "../test_common.h"
#include <stdio.h>

extern void dswap_(int *n, double *dx, int *incx, double *dy, int *incy);

static void test_dswap_basic(void) {
    TEST_SUITE("dswap_ basic");

    {
        TEST_CASE("swap [1,2,3,4] and [5,6,7,8]");
        int n = 4, incx = 1, incy = 1;
        double dx[4] = {1.0, 2.0, 3.0, 4.0};
        double dy[4] = {5.0, 6.0, 7.0, 8.0};
        dswap_(&n, dx, &incx, dy, &incy);
        double expx[4] = {5.0, 6.0, 7.0, 8.0};
        double expy[4] = {1.0, 2.0, 3.0, 4.0};
        ASSERT_TRUE(compare_double_array(dx, expx, 4, 1e-12), "dx now contains original dy");
        ASSERT_TRUE(compare_double_array(dy, expy, 4, 1e-12), "dy now contains original dx");
    }

    {
        TEST_CASE("swap single element");
        int n = 1, incx = 1, incy = 1;
        double dx[1] = {9.0};
        double dy[1] = {-4.0};
        dswap_(&n, dx, &incx, dy, &incy);
        ASSERT_EQ_DBL(dx[0], -4.0, 1e-12, "dx[0] == -4");
        ASSERT_EQ_DBL(dy[0], 9.0, 1e-12, "dy[0] == 9");
    }

    {
        TEST_CASE("IEEE sentinels swap exactly");
        int n = 3, incx = 1, incy = 1;
        double dx[3] = {NAN, -0.0, INFINITY};
        double dy[3] = {-INFINITY, 0.0, DBL_TRUE_MIN};
        double expx[3] = {-INFINITY, 0.0, DBL_TRUE_MIN};
        double expy[3] = {NAN, -0.0, INFINITY};

        dswap_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array_ieee(dx, expx, 3, 0.0), "dswap IEEE x");
        ASSERT_TRUE(compare_double_array_ieee(dy, expy, 3, 0.0), "dswap IEEE y");
    }

    {
        TEST_CASE("zero length quick return leaves vectors unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double dx[3] = {NAN, -0.0, INFINITY};
        double dy[3] = {-INFINITY, 0.0, DBL_TRUE_MIN};
        double expx[3] = {NAN, -0.0, INFINITY};
        double expy[3] = {-INFINITY, 0.0, DBL_TRUE_MIN};

        dswap_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array_ieee(dx, expx, 3, 0.0), "dswap zero length leaves x unchanged");
        ASSERT_TRUE(compare_double_array_ieee(dy, expy, 3, 0.0), "dswap zero length leaves y unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double dx[3] = {1.0, 99.0, 2.0};
        double dy[3] = {3.0, 77.0, 4.0};
        double expx[3] = {3.0, 99.0, 4.0};
        double expy[3] = {1.0, 77.0, 2.0};

        dswap_(&n, dx, &incx, dy, &incy);
        ASSERT_TRUE(compare_double_array(dx, expx, 3, 1e-12), "dswap negative stride swaps reversed x window");
        ASSERT_TRUE(compare_double_array(dy, expy, 3, 1e-12), "dswap negative stride swaps reversed y window");
    }

    {
        TEST_CASE("offset subset swap uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        double dx[7] = {50.0, 1.0, 40.0, 2.0, 30.0, 3.0, 20.0};
        double dy[7] = {60.0, 4.0, 70.0, 5.0, 80.0, 6.0, 90.0};
        double expx[7] = {50.0, 4.0, 40.0, 5.0, 30.0, 6.0, 20.0};
        double expy[7] = {60.0, 1.0, 70.0, 2.0, 80.0, 3.0, 90.0};

        dswap_(&n, &dx[1], &incx, &dy[1], &incy);
        ASSERT_TRUE(compare_double_array(dx, expx, 7, 1e-12), "dswap offset subset swaps only embedded x window");
        ASSERT_TRUE(compare_double_array(dy, expy, 7, 1e-12), "dswap offset subset swaps only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_dswap_basic();
    print_test_summary("dswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
