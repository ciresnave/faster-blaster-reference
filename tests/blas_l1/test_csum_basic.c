/* Individual test for csum_ */
#include "../test_common.h"
#include <stdio.h>

extern float _Complex csum_(const int *n, const float _Complex *x, const int *incx);

static void test_csum_basic(void) {
    TEST_CASE("csum: x=[1+1i, 2+2i, 3+3i] -> 6+6i");
    {
        int n = 3, incx = 1;
        float _Complex x[3] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I, 3.0f + 3.0f * _Complex_I};
        float _Complex result = csum_(&n, x, &incx);
        float _Complex expected = 6.0f + 6.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "csum [1+1i, 2+2i, 3+3i] should return 6+6i");
    }

    TEST_CASE("csum: n=0 -> 0+0i");
    {
        int n = 0, incx = 1;
        float _Complex x[1] = {5.0f + 5.0f * _Complex_I};
        float _Complex result = csum_(&n, x, &incx);
        float _Complex expected = 0.0f + 0.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "csum n=0 should return 0+0i");
    }

    TEST_CASE("csum: single element");
    {
        int n = 1, incx = 1;
        float _Complex x[1] = {3.0f + 4.0f * _Complex_I};
        float _Complex result = csum_(&n, x, &incx);
        float _Complex expected = 3.0f + 4.0f * _Complex_I;
        ASSERT_TRUE(cabsf(result - expected) < 1e-5f, "csum single element");
    }
}

int main(void) {
    test_csum_basic();
    print_test_summary("csum_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
