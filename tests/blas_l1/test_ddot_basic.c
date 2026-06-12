/* Individual test for ddot_ (double float dot product) */
#include "../test_common.h"
#include <stdio.h>

extern double ddot_(int *n, double *dx, int *incx, double *dy, int *incy);

static void test_ddot_basic(void) {
    TEST_SUITE("ddot_ basic");

    {
        TEST_CASE("[1,2,3,4] . [2,3,4,5] = 40.0");
        int n = 4, incx = 1, incy = 1;
        double dx[4] = {1.0, 2.0, 3.0, 4.0};
        double dy[4] = {2.0, 3.0, 4.0, 5.0};
        double result = ddot_(&n, dx, &incx, dy, &incy);
        ASSERT_EQ_DBL(result, 40.0, 1e-12, "ddot([1,2,3,4],[2,3,4,5]) == 40");
    }

    {
        TEST_CASE("[3,4] . [3,4] = 25.0");
        int n = 2, incx = 1, incy = 1;
        double dx[2] = {3.0, 4.0};
        double dy[2] = {3.0, 4.0};
        double result = ddot_(&n, dx, &incx, dy, &incy);
        ASSERT_EQ_DBL(result, 25.0, 1e-12, "ddot([3,4],[3,4]) == 25");
    }

    {
        TEST_CASE("zero length quick return yields zero even with IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        double dx[1] = {NAN};
        double dy[1] = {INFINITY};
        double result = ddot_(&n, dx, &incx, dy, &incy);

        ASSERT_EQ_DBL(result, 0.0, 1e-12, "ddot zero length == 0");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        double dx[3] = {1.0, 99.0, 2.0};
        double dy[3] = {4.0, 77.0, -1.0};
        double result = ddot_(&n, dx, &incx, dy, &incy);

        ASSERT_EQ_DBL(result, 2.0, 1e-12, "ddot negative stride == 2");
    }

    {
        TEST_CASE("offset subset dot product uses only embedded windows");
        int n = 2;
        int incx = 2;
        int incy = 2;
        double dx[5] = {99.0, 1.0, 77.0, -2.0, 55.0};
        double dy[5] = {88.0, 3.0, 66.0, 4.0, 44.0};
        double result = ddot_(&n, &dx[1], &incx, &dy[1], &incy);

        ASSERT_EQ_DBL(result, -5.0, 1e-12, "ddot offset subset == -5");
    }
}

int main(void) {
    srand(42);
    test_ddot_basic();
    print_test_summary("ddot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
