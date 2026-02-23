/* Individual test for dranges_ */
#include "../test_common.h"
#include <stdio.h>

extern void dranges_(const int *n, const double *x, const int *incx, double *minval, double *maxval, double *range_val);

static void test_dranges_basic(void) {
    TEST_CASE("dranges: x=[3,1,4,1,5] -> min=1, max=5, range=4");
    {
        int n = 5, incx = 1;
        double x[5] = {3.0, 1.0, 4.0, 1.0, 5.0};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        dranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, 1.0, 1e-10, "dranges min should be 1.0");
        ASSERT_EQ_DBL(maxval, 5.0, 1e-10, "dranges max should be 5.0");
        ASSERT_EQ_DBL(range_val, 4.0, 1e-10, "dranges range should be 4.0");
    }

    TEST_CASE("dranges: single element");
    {
        int n = 1, incx = 1;
        double x[1] = {7.0};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        dranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, 7.0, 1e-10, "dranges single min should be 7.0");
        ASSERT_EQ_DBL(maxval, 7.0, 1e-10, "dranges single max should be 7.0");
        ASSERT_EQ_DBL(range_val, 0.0, 1e-10, "dranges single range should be 0.0");
    }

    TEST_CASE("dranges: x=[-2, -1, 0, 1, 2]");
    {
        int n = 5, incx = 1;
        double x[5] = {-2.0, -1.0, 0.0, 1.0, 2.0};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        dranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, -2.0, 1e-10, "dranges min should be -2.0");
        ASSERT_EQ_DBL(maxval, 2.0, 1e-10, "dranges max should be 2.0");
        ASSERT_EQ_DBL(range_val, 4.0, 1e-10, "dranges range should be 4.0");
    }
}

int main(void) {
    test_dranges_basic();
    print_test_summary("dranges_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
