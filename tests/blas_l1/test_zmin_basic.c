/* Individual test for zmin_ */
#include "../test_common.h"
#include <stdio.h>

extern double zmin_(const int *n, const double _Complex *x, const int *incx);

static void test_zmin_basic(void) {
    TEST_CASE("zmin: x=[3+0i, 1+0i, 2+2i] min magnitude=1.0");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {3.0 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, 2.0 + 2.0 * _Complex_I};
        double result = zmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 1.0, 1e-10, "zmin: |1+0i|=1 should be min");
    }

    TEST_CASE("zmin: x=[3+4i, 1+0i, 2+0i] min magnitude=1.0");
    {
        int n = 3, incx = 1;
        double _Complex x[3] = {3.0 + 4.0 * _Complex_I, 1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double result = zmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 1.0, 1e-10, "zmin: |1+0i|=1 should be min");
    }

    TEST_CASE("zmin: single element");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double result = zmin_(&n, x, &incx);
        ASSERT_EQ_DBL(result, 5.0, 1e-10, "zmin single element |3+4i|=5");
    }
}

int main(void) {
    test_zmin_basic();
    print_test_summary("zmin_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
