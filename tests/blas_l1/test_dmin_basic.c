/* Individual test for dmin_ */
#include "../test_common.h"
#include <stdio.h>

extern double dmin_(const int *n, const double *x, const int *incx);

static void test_dmin_basic(void) {
    TEST_CASE("dmin: x=[3,1,4,1,5]");
    {
        int n = 5, incx = 1;
        double x[5] = {3.0, 1.0, 4.0, 1.0, 5.0};
        double result = dmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 1.0, 1e-10, "dmin should return 1.0");
    }

    TEST_CASE("dmin: single element");
    {
        int n = 1, incx = 1;
        double x[1] = {42.0};
        double result = dmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 42.0, 1e-10, "dmin single element");
    }

    TEST_CASE("dmin: negative values");
    {
        int n = 4, incx = 1;
        double x[4] = {-5.0, -1.0, -3.0, -2.0};
        double result = dmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, -5.0, 1e-10, "dmin negative values should return -5.0");
    }
}

int main(void) {
    test_dmin_basic();
    print_test_summary("dmin_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
