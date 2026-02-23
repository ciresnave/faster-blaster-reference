/* Individual test for cmax_ */
#include "../test_common.h"
#include <stdio.h>

extern float cmax_(const int *n, const float _Complex *x, const int *incx);

static void test_cmax_basic(void) {
    TEST_CASE("cmax: x=[1+0i, 0+2i, 1+1i] max magnitude=2.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {1.0f + 0.0f * _Complex_I, 0.0f + 2.0f * _Complex_I, 1.0f + 1.0f * _Complex_I};
        float result = cmax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 2.0f, 1e-6f, "cmax: |0+2i|=2 should be max");
    }

    TEST_CASE("cmax: x=[3+4i, 1+0i] max magnitude=5.0");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {3.0f + 4.0f * _Complex_I, 1.0f + 0.0f * _Complex_I};
        float result = cmax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-6f, "cmax: |3+4i|=5 should be max");
    }

    TEST_CASE("cmax: single element");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {0.0f + 6.0f * _Complex_I};
        float result = cmax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 6.0f, 1e-6f, "cmax single element magnitude");
    }
}

int main(void) {
    test_cmax_basic();
    print_test_summary("cmax_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
