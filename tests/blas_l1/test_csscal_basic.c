/* Individual test for csscal_ (single complex scale by real float scalar) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void csscal_(int *n, const float *sa, float _Complex *cx, int *incx);

static void test_csscal_basic(void) {
    TEST_SUITE("csscal_ basic");

    {
        TEST_CASE("scale [(1+2i),(3+4i)] by real 2.0f");
        int n = 2, incx = 1;
        float sa = 2.0f;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0] - (2.0f + 4.0f * _Complex_I)) < 1e-6f, "cx[0] == 2+4i");
        ASSERT_TRUE(cabsf(cx[1] - (6.0f + 8.0f * _Complex_I)) < 1e-6f, "cx[1] == 6+8i");
    }

    {
        TEST_CASE("scale by real 0.0f zeroes vector");
        int n = 2, incx = 1;
        float sa = 0.0f;
        float _Complex cx[2] = {3.0f + 4.0f * _Complex_I, -1.0f + 2.0f * _Complex_I};
        csscal_(&n, &sa, cx, &incx);
        ASSERT_TRUE(cabsf(cx[0]) < 1e-6f, "cx[0] == 0+0i");
        ASSERT_TRUE(cabsf(cx[1]) < 1e-6f, "cx[1] == 0+0i");
    }
}

int main(void) {
    srand(42);
    test_csscal_basic();
    print_test_summary("csscal_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
