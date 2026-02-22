/* Individual test for cscal_ (single complex scale by complex scalar) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void cscal_(int *n, const float _Complex *ca, float _Complex *cx, int *incx);

static void test_cscal_basic(void) {
    TEST_SUITE("cscal_ basic");

    {
        TEST_CASE("scale [(1+0i),(0+1i)] by (2+0i)");
        int n = 2, incx = 1;
        float _Complex ca = 2.0f + 0.0f * _Complex_I;
        float _Complex cx[2] = {1.0f + 0.0f * _Complex_I, 0.0f + 1.0f * _Complex_I};
        cscal_(&n, &ca, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0] - (2.0f + 0.0f * _Complex_I)) < 1e-6f, "cx[0] == 2+0i");
        ASSERT_TRUE(cabsf(cx[1] - (0.0f + 2.0f * _Complex_I)) < 1e-6f, "cx[1] == 0+2i");
    }

    {
        TEST_CASE("scale [(1+1i)] by (1+1i) = (0+2i)");
        int n = 1, incx = 1;
        float _Complex ca = 1.0f + 1.0f * _Complex_I;
        float _Complex cx[1] = {1.0f + 1.0f * _Complex_I};
        cscal_(&n, &ca, cx, &incx);
        float _Complex expected = 0.0f + 2.0f * _Complex_I;
        ASSERT_TRUE(cabsf(cx[0] - expected) < 1e-6f, "cx[0] == 0+2i");
    }
}

int main(void) {
    srand(42);
    test_cscal_basic();
    print_test_summary("cscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
