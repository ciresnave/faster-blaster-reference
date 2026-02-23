/* Individual test for cranges_ */
#include "../test_common.h"
#include <stdio.h>

extern void cranges_(const int *n, const float _Complex *x, const int *incx, float *minval, float *maxval,
                     float *range_val);

static void test_cranges_basic(void) {
    TEST_CASE("cranges: x=[1+0i, 0+2i, 3+4i] -> min=1.0, max=5.0, range=4.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {1.0f + 0.0f * _Complex_I, 0.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        cranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, 1.0f, 1e-6f, "cranges min magnitude should be 1.0");
        ASSERT_EQ_FLT(maxval, 5.0f, 1e-6f, "cranges max magnitude should be 5.0");
        ASSERT_EQ_FLT(range_val, 4.0f, 1e-6f, "cranges range should be 4.0");
    }

    TEST_CASE("cranges: single element");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        cranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, 5.0f, 1e-6f, "cranges single min magnitude");
        ASSERT_EQ_FLT(maxval, 5.0f, 1e-6f, "cranges single max magnitude");
        ASSERT_EQ_FLT(range_val, 0.0f, 1e-6f, "cranges single range=0");
    }

    TEST_CASE("cranges: x=[2+0i, 2+0i] all equal magnitudes");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {2.0f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        cranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, 2.0f, 1e-6f, "cranges equal min");
        ASSERT_EQ_FLT(maxval, 2.0f, 1e-6f, "cranges equal max");
        ASSERT_EQ_FLT(range_val, 0.0f, 1e-6f, "cranges equal range=0");
    }
}

int main(void) {
    test_cranges_basic();
    print_test_summary("cranges_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
