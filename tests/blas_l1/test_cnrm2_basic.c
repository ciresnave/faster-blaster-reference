/* Individual test for cnrm2_ */
#include "../test_common.h"
#include <stdio.h>

extern float cnrm2_(const int *n, const float _Complex *x, const int *incx);

static void test_cnrm2_basic(void) {
    TEST_CASE("cnrm2: x=[3+4i] -> 5.0");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 5.0f, 1e-6f, "cnrm2 |3+4i| should be 5.0");
    }

    TEST_CASE("cnrm2: x=[1+0i, 0+1i] -> sqrt(2)");
    {
        int n = 2, incx = 1;
        float _Complex x[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_TRUE(fabsf(result - 1.41421f) < 1e-4f, "cnrm2 sqrt(2) mismatch");
    }

    TEST_CASE("cnrm2: zero vector -> 0.0");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {0.0f, 0.0f, 0.0f};
        float result = cnrm2_(&n, x, &incx);
        ASSERT_EQ_FLT(result, 0.0f, 1e-6f, "cnrm2 zero vector should be 0.0");
    }
}

int main(void) {
    test_cnrm2_basic();
    print_test_summary("cnrm2_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
