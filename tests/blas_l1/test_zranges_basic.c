/* Individual test for zranges_ */
#include "../test_common.h"
#include <stdio.h>

extern void zranges_(const int *n, const double _Complex *x, const int *incx, double *minval, double *maxval,
                     double *range_val);

static void test_zranges_basic(void) {
    TEST_CASE("zranges: x=[1+0i, 0+2i, 3+4i] -> min=1.0, max=5.0, range=4.0");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {1.0 + 0.0 * _Complex_I, 0.0 + 2.0 * _Complex_I, 3.0 + 4.0 * _Complex_I};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        zranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, 1.0, 1e-10, "zranges min magnitude should be 1.0");
        ASSERT_EQ_DBL(maxval, 5.0, 1e-10, "zranges max magnitude should be 5.0");
        ASSERT_EQ_DBL(range_val, 4.0, 1e-10, "zranges range should be 4.0");
    }

    TEST_CASE("zranges: single element");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        zranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, 5.0, 1e-10, "zranges single min magnitude");
        ASSERT_EQ_DBL(maxval, 5.0, 1e-10, "zranges single max magnitude");
        ASSERT_EQ_DBL(range_val, 0.0, 1e-10, "zranges single range=0");
    }

    TEST_CASE("zranges: x=[2+0i, 2+0i] all equal magnitudes");
    {
        int n = 2, incx = 1;
        double _Complex x[2] = {2.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double minval = 0.0, maxval = 0.0, range_val = 0.0;
        zranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_DBL(minval, 2.0, 1e-10, "zranges equal min");
        ASSERT_EQ_DBL(maxval, 2.0, 1e-10, "zranges equal max");
        ASSERT_EQ_DBL(range_val, 0.0, 1e-10, "zranges equal range=0");
    }
}

int main(void) {
    test_zranges_basic();
    print_test_summary("zranges_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
