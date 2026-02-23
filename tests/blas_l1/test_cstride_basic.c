/* Individual test for cstride_ */
#include "../test_common.h"
#include <stdio.h>

extern void cstride_(const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx,
                     float _Complex *y, const int *incy, const int *stride);

static void test_cstride_basic(void) {
    TEST_CASE("cstride: n=1, stride=2, alpha=1+0i");
    {
        int n = 1, incx = 1, incy = 1, stride = 2;
        float _Complex alpha = 1.0f + 0.0f * _Complex_I;
        float _Complex x[2] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I};
        float _Complex y[2] = {3.0f + 0.0f * _Complex_I, 4.0f + 0.0f * _Complex_I};
        cstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabsf(y[0] - (4.0f + 1.0f * _Complex_I)) < 1e-5f, "cstride stride=2 y[0] mismatch");
        ASSERT_TRUE(cabsf(y[1] - (6.0f + 2.0f * _Complex_I)) < 1e-5f, "cstride stride=2 y[1] mismatch");
    }

    TEST_CASE("cstride: n=2, stride=1, alpha=1+0i");
    {
        int n = 2, incx = 1, incy = 1, stride = 1;
        float _Complex alpha = 1.0f + 0.0f * _Complex_I;
        float _Complex x[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        float _Complex y[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        cstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabsf(y[0] - (1.0f + 0.0f * _Complex_I)) < 1e-5f, "cstride stride=1 y[0] mismatch");
        ASSERT_TRUE(cabsf(y[1] - (0.0f + 1.0f * _Complex_I)) < 1e-5f, "cstride stride=1 y[1] mismatch");
    }

    TEST_CASE("cstride: alpha=0+0i -> y unchanged");
    {
        int n = 2, incx = 1, incy = 1, stride = 1;
        float _Complex alpha = 0.0f + 0.0f * _Complex_I;
        float _Complex x[2] = {5.0f + 5.0f * _Complex_I, 6.0f + 6.0f * _Complex_I};
        float _Complex y[2] = {1.0f + 0.0f * _Complex_I, 2.0f + 0.0f * _Complex_I};
        cstride_(&n, &alpha, x, &incx, y, &incy, &stride);
        ASSERT_TRUE(cabsf(y[0] - (1.0f + 0.0f * _Complex_I)) < 1e-5f, "cstride alpha=0 y[0] unchanged");
        ASSERT_TRUE(cabsf(y[1] - (2.0f + 0.0f * _Complex_I)) < 1e-5f, "cstride alpha=0 y[1] unchanged");
    }
}

int main(void) {
    test_cstride_basic();
    print_test_summary("cstride_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
