/* Individual test for sranges_ */
#include "../test_common.h"
#include <stdio.h>

extern void sranges_(const int *n, const float *x, const int *incx, float *minval, float *maxval, float *range_val);

static void test_sranges_basic(void) {
    TEST_CASE("sranges: x=[3,1,4,1,5] -> min=1, max=5, range=4");
    {
        int n = 5, incx = 1;
        float x[5] = {3.0f, 1.0f, 4.0f, 1.0f, 5.0f};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        sranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, 1.0f, 1e-6f, "sranges min should be 1.0");
        ASSERT_EQ_FLT(maxval, 5.0f, 1e-6f, "sranges max should be 5.0");
        ASSERT_EQ_FLT(range_val, 4.0f, 1e-6f, "sranges range should be 4.0");
    }

    TEST_CASE("sranges: single element -> min=max=range=0");
    {
        int n = 1, incx = 1;
        float x[1] = {7.0f};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        sranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, 7.0f, 1e-6f, "sranges single min should be 7.0");
        ASSERT_EQ_FLT(maxval, 7.0f, 1e-6f, "sranges single max should be 7.0");
        ASSERT_EQ_FLT(range_val, 0.0f, 1e-6f, "sranges single range should be 0.0");
    }

    TEST_CASE("sranges: x=[-2, -1, 0, 1, 2]");
    {
        int n = 5, incx = 1;
        float x[5] = {-2.0f, -1.0f, 0.0f, 1.0f, 2.0f};
        float minval = 0.0f, maxval = 0.0f, range_val = 0.0f;
        sranges_(&n, x, &incx, &minval, &maxval, &range_val);
        ASSERT_EQ_FLT(minval, -2.0f, 1e-6f, "sranges min should be -2.0");
        ASSERT_EQ_FLT(maxval, 2.0f, 1e-6f, "sranges max should be 2.0");
        ASSERT_EQ_FLT(range_val, 4.0f, 1e-6f, "sranges range should be 4.0");
    }
}

int main(void) {
    test_sranges_basic();
    print_test_summary("sranges_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
