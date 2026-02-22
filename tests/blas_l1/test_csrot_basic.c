/* Individual test for csrot_ (real Givens rotation applied to complex float vectors) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void csrot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c, const float *s);

static void test_csrot_basic(void) {
    TEST_SUITE("csrot_ basic");

    {
        TEST_CASE("csrot: identity rotation c=1, s=0 leaves x, y unchanged");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 2.0f * _Complex_I};
        float _Complex cy[1] = {3.0f + 4.0f * _Complex_I};
        float c = 1.0f, s = 0.0f;
        float _Complex orig_cx = cx[0], orig_cy = cy[0];
        csrot_(&n, cx, &incx, cy, &incy, &c, &s);
        ASSERT_TRUE(cabsf(cx[0] - orig_cx) < 1e-6f, "cx unchanged with c=1, s=0");
        ASSERT_TRUE(cabsf(cy[0] - orig_cy) < 1e-6f, "cy unchanged with c=1, s=0");
    }

    {
        TEST_CASE("csrot: c=0, s=1 swaps x and y (with sign change on y)");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 0.0f * _Complex_I};
        float c = 0.0f, s = 1.0f;
        csrot_(&n, cx, &incx, cy, &incy, &c, &s);
        /* x' = c*x + s*y = 0*(1+0i) + 1*(0+0i) = 0+0i */
        /* y' = -s*x + c*y = -1*(1+0i) + 0*(0+0i) = -1+0i */
        ASSERT_TRUE(cabsf(cx[0] - (0.0f + 0.0f * _Complex_I)) < 1e-6f, "cx[0] == 0+0i");
        ASSERT_TRUE(cabsf(cy[0] - (-1.0f + 0.0f * _Complex_I)) < 1e-6f, "cy[0] == -1+0i");
    }
}

int main(void) {
    srand(42);
    test_csrot_basic();
    print_test_summary("csrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
