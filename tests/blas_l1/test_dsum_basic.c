/* Individual test for dsum_ */
#include "../test_common.h"
#include <stdio.h>

extern double dsum_(const int *n, const double *x, const int *incx);

static void test_dsum_basic(void) {
    TEST_CASE("dsum: x=[1,2,3,4] -> 10.0");
    {
        int n = 4, incx = 1;
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double result = dsum_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 10.0, 1e-10, "dsum [1,2,3,4] should return 10.0");
    }

    TEST_CASE("dsum: n=0 -> 0.0");
    {
        int n = 0, incx = 1;
        double x[1] = {5.0};
        double result = dsum_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 0.0, 1e-10, "dsum n=0 should return 0.0");
    }

    TEST_CASE("dsum: single element");
    {
        int n = 1, incx = 1;
        double x[1] = {7.0};
        double result = dsum_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 7.0, 1e-10, "dsum single element");
    }
}

int main(void) {
    test_dsum_basic();
    print_test_summary("dsum_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
