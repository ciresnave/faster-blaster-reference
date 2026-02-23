/* Individual test for smax_ */
#include "../test_common.h"
#include <stdio.h>

extern float smax_(const int *n, const float *x, const int *incx);

static void test_smax_basic(void) {
    TEST_CASE("smax: x=[3,1,4,1,5,9]");
    {
        int n = 6, incx = 1;
        float x[6] = {3.0f, 1.0f, 4.0f, 1.0f, 5.0f, 9.0f};
        float result = smax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 9.0f, 1e-6f, "smax should return 9.0");
    }

    TEST_CASE("smax: single element");
    {
        int n = 1, incx = 1;
        float x[1] = {42.0f};
        float result = smax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 42.0f, 1e-6f, "smax single element");
    }

    TEST_CASE("smax: all equal");
    {
        int n = 4, incx = 1;
        float x[4] = {7.0f, 7.0f, 7.0f, 7.0f};
        float result = smax_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 7.0f, 1e-6f, "smax all-equal");
    }
}

int main(void) {
    test_smax_basic();
    print_test_summary("smax_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
