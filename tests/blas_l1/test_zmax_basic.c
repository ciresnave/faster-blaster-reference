/* Individual test for zmax_ */
#include "../test_common.h"
#include <stdio.h>

extern double zmax_(const int *n, const double _Complex *x, const int *incx);

static void test_zmax_basic(void) {
    TEST_CASE("zmax: x=[1+0i, 0+2i, 1+1i] max magnitude=2.0");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {1.0 + 0.0 * _Complex_I, 0.0 + 2.0 * _Complex_I, 1.0 + 1.0 * _Complex_I};
        double result = zmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 2.0, 1e-10, "zmax: |0+2i|=2 should be max");
    }

    TEST_CASE("zmax: x=[3+4i, 1+0i] max magnitude=5.0");
    {
        int n = 2, incx = 1;
        double _Complex x[2] = {3.0 + 4.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
        double result = zmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1e-10, "zmax: |3+4i|=5 should be max");
    }

    TEST_CASE("zmax: single element");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {0.0 + 6.0 * _Complex_I};
        double result = zmax_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 6.0, 1e-10, "zmax single element magnitude");
    }
}

int main(void) {
    test_zmax_basic();
    print_test_summary("zmax_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
