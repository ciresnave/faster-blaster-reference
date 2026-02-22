/* Individual test for caxpy_ (single complex AXPY) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void caxpy_(int *n, const float _Complex *ca, const float _Complex *cx, int *incx, float _Complex *cy,
                   int *incy);

static void test_caxpy_basic(void) {
    TEST_SUITE("caxpy_ basic");

    {
        TEST_CASE("n=2, alpha=2+0i, x=[(1+1i),(2+2i)], y=[(3+0i),(4+0i)]");
        int n = 2, incx = 1, incy = 1;
        float _Complex alpha = 2.0f + 0.0f * _Complex_I;
        float _Complex cx[2] = {1.0f + 1.0f * _Complex_I, 2.0f + 2.0f * _Complex_I};
        float _Complex cy[2] = {3.0f + 0.0f * _Complex_I, 4.0f + 0.0f * _Complex_I};
        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        float _Complex exp0 = 5.0f + 2.0f * _Complex_I;
        float _Complex exp1 = 8.0f + 4.0f * _Complex_I;
        ASSERT_TRUE(cabsf(cy[0] - exp0) < 1e-6f, "cy[0] == 5+2i");
        ASSERT_TRUE(cabsf(cy[1] - exp1) < 1e-6f, "cy[1] == 8+4i");
    }

    {
        TEST_CASE("n=1, alpha=1+1i, x=[(1+0i)], y=[(0+0i)]");
        int n = 1, incx = 1, incy = 1;
        float _Complex alpha = 1.0f + 1.0f * _Complex_I;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 0.0f * _Complex_I};
        caxpy_(&n, &alpha, cx, &incx, cy, &incy);
        float _Complex expected = 1.0f + 1.0f * _Complex_I;
        ASSERT_TRUE(cabsf(cy[0] - expected) < 1e-6f, "cy[0] == 1+1i");
    }
}

int main(void) {
    srand(42);
    test_caxpy_basic();
    print_test_summary("caxpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
