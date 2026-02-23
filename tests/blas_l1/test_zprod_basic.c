/* Individual test for zprod_ */
#include "../test_common.h"
#include <stdio.h>

extern double _Complex zprod_(const int *n, const double _Complex *x, const int *incx);

static void test_zprod_basic(void) {
    TEST_CASE("zprod: x=[1+0i, 2+0i] -> 2+0i");
    {
        int n = 2, incx = 1;
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double _Complex result = zprod_(&n, x, &incx);
        double _Complex expected = 2.0 + 0.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zprod [1+0i, 2+0i] should return 2+0i");
    }

    TEST_CASE("zprod: x=[1+1i, 1-1i] -> 2+0i");
    {
        int n = 2, incx = 1;
        double _Complex x[2] = {1.0 + 1.0 * _Complex_I, 1.0 - 1.0 * _Complex_I};
        double _Complex result = zprod_(&n, x, &incx);
        /* (1+i)(1-i) = 2 */
        double _Complex expected = 2.0 + 0.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zprod (1+i)(1-i) should return 2+0i");
    }

    TEST_CASE("zprod: n=1 edge case");
    {
        int n = 1, incx = 1;
        double _Complex x[1] = {3.0 + 0.0 * _Complex_I};
        double _Complex result = zprod_(&n, x, &incx);
        double _Complex expected = 3.0 + 0.0 * _Complex_I;
        ASSERT_TRUE(cabs(result - expected) < 1e-10, "zprod single element should return itself");
    }
}

int main(void) {
    test_zprod_basic();
    print_test_summary("zprod_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
