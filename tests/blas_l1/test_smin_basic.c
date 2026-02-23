/* Individual test for smin_ */
#include "../test_common.h"
#include <stdio.h>

extern float smin_(const int *n, const float *x, const int *incx);

static void test_smin_basic(void) {
    TEST_CASE("smin: x=[3,1,4,1,5]");
    {
        int n = 5, incx = 1;
        float x[5] = {3.0f, 1.0f, 4.0f, 1.0f, 5.0f};
        float result = smin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 1.0f, 1e-6f, "smin should return 1.0");
    }

    TEST_CASE("smin: single element");
    {
        int n = 1, incx = 1;
        float x[1] = {42.0f};
        float result = smin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 42.0f, 1e-6f, "smin single element");
    }

    TEST_CASE("smin: negative values");
    {
        int n = 4, incx = 1;
        float x[4] = {-5.0f, -1.0f, -3.0f, -2.0f};
        float result = smin_(&n, x, &incx);
        ASSERT_EQ_FLT(result, -5.0f, 1e-6f, "smin negative values should return -5.0");
    }
}

int main(void) {
    test_smin_basic();
    print_test_summary("smin_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
