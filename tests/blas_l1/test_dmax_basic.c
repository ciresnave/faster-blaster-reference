/* Individual test for dmax_ */
#include "../test_common.h"
#include <stdio.h>

extern double dmax_(const int *n, const double *x, const int *incx);

static void test_dmax_basic(void) {
    TEST_CASE("dmax: x=[3,1,4,1,5,9]");
    {
        int n = 6, incx = 1;
        double x[6] = {3.0, 1.0, 4.0, 1.0, 5.0, 9.0};
        double result = dmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 9.0, 1e-10, "dmax should return 9.0");
    }

    TEST_CASE("dmax: single element");
    {
        int n = 1, incx = 1;
        double x[1] = {42.0};
        double result = dmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 42.0, 1e-10, "dmax single element");
    }

    TEST_CASE("dmax: negative values");
    {
        int n = 4, incx = 1;
        double x[4] = {-5.0, -1.0, -3.0, -2.0};
        double result = dmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, -1.0, 1e-10, "dmax negative values should return -1.0");
    }
}

int main(void) {
    test_dmax_basic();
    print_test_summary("dmax_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
