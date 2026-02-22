/* Individual test for dasum_ (double float absolute sum) */
#include "../test_common.h"
#include <stdio.h>

extern double dasum_(int *n, const double *dx, int *incx);

static void test_dasum_basic(void) {
    TEST_SUITE("dasum_ basic");

    {
        TEST_CASE("dasum([-1,2,-3,4]) = 10.0");
        int n = 4, incx = 1;
        double dx[4] = {-1.0, 2.0, -3.0, 4.0};
        double result = dasum_(&n, dx, &incx);
        ASSERT_EQ_DBL(result, 10.0, 1e-12, "dasum([-1,2,-3,4]) == 10");
    }

    {
        TEST_CASE("dasum([1,1,1]) = 3.0");
        int n = 3, incx = 1;
        double dx[3] = {1.0, 1.0, 1.0};
        double result = dasum_(&n, dx, &incx);
        ASSERT_EQ_DBL(result, 3.0, 1e-12, "dasum([1,1,1]) == 3");
    }
}

int main(void) {
    srand(42);
    test_dasum_basic();
    print_test_summary("dasum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
