/* Individual test for dprod_ */
#include "../test_common.h"
#include <stdio.h>

extern double dprod_(const int *n, const double *x, const int *incx);

static void test_dprod_basic(void) {
    TEST_CASE("dprod: x=[1,2,3,4] -> 24.0");
    {
        int n = 4, incx = 1;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double result = dprod_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 24.0, 1e-10, "dprod [1,2,3,4] should return 24.0");
    }

    TEST_CASE("dprod: n=0 -> 1.0 (identity)");
    {
        int n = 0, incx = 1;
        double x[1] = {5.0};
        double result = dprod_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 1.0, 1e-10, "dprod n=0 should return identity 1.0");
    }

    TEST_CASE("dprod: single element");
    {
        int n = 1, incx = 1;
        double x[1] = {7.0};
        double result = dprod_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 7.0, 1e-10, "dprod single element");
    }
}

int main(void) {
    test_dprod_basic();
    print_test_summary("dprod_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
