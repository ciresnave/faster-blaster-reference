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
}

int main(void) {
    srand(42);
    test_ddot_basic();
    print_test_summary("ddot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
