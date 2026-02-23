/* Individual test for cmask_ */
#include "../test_common.h"
#include <stdio.h>

extern void cmask_(const int *n, const float _Complex *x, const int *incx, const int *mask, float _Complex *y,
                   const int *incy);

static void test_cmask_basic(void) {
    TEST_CASE("cmask: n=4, mask=[1,0,1,0]");
    {
        int n = 4, incx = 1, incy = 1;
        float _Complex x[4] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I, 3.0f + 3.0f * _Complex_I,
                               4.0f + 4.0f * _Complex_I};
        int mask[4] = {1, 0, 1, 0};
        float _Complex y[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        cmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabsf(y[0] - (1.0f + 1.0f * _Complex_I)) < 1e-5f, "cmask y[0] mismatch");
        ASSERT_TRUE(cabsf(y[1] - (0.0f + 0.0f * _Complex_I)) < 1e-5f, "cmask y[1] should be zero");
        ASSERT_TRUE(cabsf(y[2] - (3.0f + 3.0f * _Complex_I)) < 1e-5f, "cmask y[2] mismatch");
        ASSERT_TRUE(cabsf(y[3] - (0.0f + 0.0f * _Complex_I)) < 1e-5f, "cmask y[3] should be zero");
    }

    TEST_CASE("cmask: all masked out");
    {
        int n = 2, incx = 1, incy = 1;
        float _Complex x[2] = {5.0f + 5.0f * _Complex_I, 6.0f + 6.0f * _Complex_I};
        int mask[2] = {0, 0};
        float _Complex y[2] = {9.0f + 0.0f * _Complex_I, 9.0f + 0.0f * _Complex_I};
        cmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabsf(y[0] - (9.0f + 0.0f * _Complex_I)) < 1e-5f, "cmask all-zeros mask y[0] unchanged");
        ASSERT_TRUE(cabsf(y[1] - (9.0f + 0.0f * _Complex_I)) < 1e-5f, "cmask all-zeros mask y[1] unchanged");
    }

    TEST_CASE("cmask: all masked in");
    {
        int n = 2, incx = 1, incy = 1;
        float _Complex x[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        int mask[2] = {1, 1};
        float _Complex y[2] = {0.0f, 0.0f};
        cmask_(&n, x, &incx, mask, y, &incy);
        ASSERT_TRUE(cabsf(y[0] - (1.0f + 2.0f * _Complex_I)) < 1e-5f, "cmask all-ones y[0] mismatch");
        ASSERT_TRUE(cabsf(y[1] - (3.0f + 4.0f * _Complex_I)) < 1e-5f, "cmask all-ones y[1] mismatch");
    }
}

int main(void) {
    test_cmask_basic();
    print_test_summary("cmask_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
