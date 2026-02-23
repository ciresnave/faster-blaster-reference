/* Individual test for crange_ */
#include "../test_common.h"
#include <stdio.h>

extern void crange_(const int *n, const float _Complex *start, const float _Complex *step, float _Complex *x);

static void test_crange_basic(void) {
    TEST_CASE("crange: n=3, start=1+0i, step=0+1i -> [1+0i, 1+1i, 1+2i]");
    {
        int n = 3;
        float _Complex start = 1.0f + 0.0f * _Complex_I;
        float _Complex step = 0.0f + 1.0f * _Complex_I;
        float _Complex x[3] = {0.0f, 0.0f, 0.0f};
        crange_(&n, &start, &step, x);
        ASSERT_TRUE(cabsf(x[0] - (1.0f + 0.0f * _Complex_I)) < 1e-5f, "crange x[0] mismatch");
        ASSERT_TRUE(cabsf(x[1] - (1.0f + 1.0f * _Complex_I)) < 1e-5f, "crange x[1] mismatch");
        ASSERT_TRUE(cabsf(x[2] - (1.0f + 2.0f * _Complex_I)) < 1e-5f, "crange x[2] mismatch");
    }

    TEST_CASE("crange: n=3, start=0+0i, step=1+1i -> [0+0i, 1+1i, 2+2i]");
    {
        int n = 3;
        float _Complex start = 0.0f + 0.0f * _Complex_I;
        float _Complex step = 1.0f + 1.0f * _Complex_I;
        float _Complex x[3] = {0.0f, 0.0f, 0.0f};
        crange_(&n, &start, &step, x);
        ASSERT_TRUE(cabsf(x[0] - (0.0f + 0.0f * _Complex_I)) < 1e-5f, "crange x[0] zero mismatch");
        ASSERT_TRUE(cabsf(x[1] - (1.0f + 1.0f * _Complex_I)) < 1e-5f, "crange x[1] mismatch");
        ASSERT_TRUE(cabsf(x[2] - (2.0f + 2.0f * _Complex_I)) < 1e-5f, "crange x[2] mismatch");
    }

    TEST_CASE("crange: n=1");
    {
        int n = 1;
        float _Complex start = 3.0f + 4.0f * _Complex_I;
        float _Complex step = 1.0f + 0.0f * _Complex_I;
        float _Complex x[1] = {0.0f};
        crange_(&n, &start, &step, x);
        ASSERT_TRUE(cabsf(x[0] - (3.0f + 4.0f * _Complex_I)) < 1e-5f, "crange single element");
    }
}

int main(void) {
    test_crange_basic();
    print_test_summary("crange_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
