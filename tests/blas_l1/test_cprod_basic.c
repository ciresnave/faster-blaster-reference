/* Individual test for cprod_ */
#include "../test_common.h"
#include <stdio.h>

extern float _Complex cprod_(const int *n, const float _Complex *x, const int *incx);

static void test_cprod_basic(void) {
    TEST_CASE("cprod: x=[1+0i, 2+0i] -> 2+0i");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {1.0f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I};
        float _Complex result = cprod_(&n, x, &incx);
        float _Complex expected = 2.0f + 0.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "cprod [1+0i, 2+0i] should return 2+0i");
    }

    TEST_CASE("cprod: x=[1+1i, 1-1i] -> 2+0i");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {1.0f + 1.0f * _Complex_I, 1.0f - 1.0f * _Complex_I};
        float _Complex result = cprod_(&n, x, &incx);
        /* (1+i)(1-i) = 1 - i^2 = 1+1 = 2 */
        float _Complex expected = 2.0f + 0.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "cprod (1+i)(1-i) should return 2+0i");
    }

    TEST_CASE("cprod: n=1 edge case");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 0.0f * _Complex_I};
        float _Complex result = cprod_(&n, x, &incx);
        float _Complex expected = 3.0f + 0.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "cprod single element should return itself");
    }
}

int main(void) {
    test_cprod_basic();
    print_test_summary("cprod_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
