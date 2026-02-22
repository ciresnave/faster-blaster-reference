/* Individual test for crot_ (complex Givens rotation, real c and complex s) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c, const float _Complex *s);

static void test_crot_basic(void) {
    TEST_SUITE("crot_ basic");

    {
        TEST_CASE("crot: identity c=1, s=(0+0i) leaves x unchanged");
        int n = 2, incx = 1, incy = 1;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        float _Complex cy[2] = {5.0f + 6.0f * _Complex_I, 7.0f + 8.0f * _Complex_I};
        float c = 1.0f;
        float _Complex s = 0.0f + 0.0f * _Complex_I;
        float _Complex orig_cx0 = cx[0], orig_cx1 = cx[1];
        crot_(&n, cx, &incx, cy, &incy, &c, &s);
        ASSERT_TRUE(cabsf(cx[0] - orig_cx0) < 1e-6f, "cx[0] unchanged with identity");
        ASSERT_TRUE(cabsf(cx[1] - orig_cx1) < 1e-6f, "cx[1] unchanged with identity");
    }

    {
        TEST_CASE("crot: c=0, s=(1+0i): x' = s*y = cy");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {2.0f + 3.0f * _Complex_I};
        float _Complex cy[1] = {4.0f + 5.0f * _Complex_I};
        float c = 0.0f;
        float _Complex s = 1.0f + 0.0f * _Complex_I;
        /* x' = c*x + s*y = 0*(2+3i) + (1+0i)*(4+5i) = 4+5i */
        float _Complex expected_cx = 4.0f + 5.0f * _Complex_I;
        crot_(&n, cx, &incx, cy, &incy, &c, &s);
        ASSERT_TRUE(cabsf(cx[0] - expected_cx) < 1e-6f, "cx[0] == 4+5i");
    }
}

int main(void) {
    srand(42);
    test_crot_basic();
    print_test_summary("crot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
