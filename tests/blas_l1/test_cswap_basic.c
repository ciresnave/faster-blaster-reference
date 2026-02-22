/* Individual test for cswap_ (single complex swap) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern void cswap_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy);

static void test_cswap_basic(void) {
    TEST_SUITE("cswap_ basic");

    {
        TEST_CASE("swap 2 complex elements");
        int n = 2, incx = 1, incy = 1;
        float _Complex cx[2] = {1.0f + 2.0f * _Complex_I, 3.0f + 4.0f * _Complex_I};
        float _Complex cy[2] = {5.0f + 6.0f * _Complex_I, 7.0f + 8.0f * _Complex_I};
        float _Complex orig_cx0 = cx[0], orig_cx1 = cx[1];
        float _Complex orig_cy0 = cy[0], orig_cy1 = cy[1];
        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cx[0] - orig_cy0) < 1e-6f, "cx[0] now holds original cy[0]");
        ASSERT_TRUE(cabsf(cx[1] - orig_cy1) < 1e-6f, "cx[1] now holds original cy[1]");
        ASSERT_TRUE(cabsf(cy[0] - orig_cx0) < 1e-6f, "cy[0] now holds original cx[0]");
        ASSERT_TRUE(cabsf(cy[1] - orig_cx1) < 1e-6f, "cy[1] now holds original cx[1]");
    }

    {
        TEST_CASE("swap single complex element");
        int n = 1, incx = 1, incy = 1;
        float _Complex cx[1] = {1.0f + 0.0f * _Complex_I};
        float _Complex cy[1] = {0.0f + 1.0f * _Complex_I};
        cswap_(&n, cx, &incx, cy, &incy);
        ASSERT_TRUE(cabsf(cx[0] - (0.0f + 1.0f * _Complex_I)) < 1e-6f, "cx[0] == 0+1i");
        ASSERT_TRUE(cabsf(cy[0] - (1.0f + 0.0f * _Complex_I)) < 1e-6f, "cy[0] == 1+0i");
    }
}

int main(void) {
    srand(42);
    test_cswap_basic();
    print_test_summary("cswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
