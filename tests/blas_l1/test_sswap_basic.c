/* Individual test for sswap_ (single float swap) */
#include "../test_common.h"
#include <stdio.h>

extern void sswap_(int *n, float *sx, int *incx, float *sy, int *incy);

static void test_sswap_basic(void) {
    TEST_SUITE("sswap_ basic");

    {
        TEST_CASE("swap [1,2,3] and [4,5,6]");
        int n = 3, incx = 1, incy = 1;
        float sx[3] = {1.0f, 2.0f, 3.0f};
        float sy[3] = {4.0f, 5.0f, 6.0f};
        sswap_(&n, sx, &incx, sy, &incy);
        float expx[3] = {4.0f, 5.0f, 6.0f};
        float expy[3] = {1.0f, 2.0f, 3.0f};
        ASSERT_TRUE(compare_float_array(sx, expx, 3, 1e-6f), "sx now contains original sy");
        ASSERT_TRUE(compare_float_array(sy, expy, 3, 1e-6f), "sy now contains original sx");
    }

    {
        TEST_CASE("swap single element");
        int n = 1, incx = 1, incy = 1;
        float sx[1] = {7.0f};
        float sy[1] = {-3.0f};
        sswap_(&n, sx, &incx, sy, &incy);
        ASSERT_EQ_FLT(sx[0], -3.0f, 1e-6f, "sx[0] == -3");
        ASSERT_EQ_FLT(sy[0], 7.0f, 1e-6f, "sy[0] == 7");
    }
}

int main(void) {
    srand(42);
    test_sswap_basic();
    print_test_summary("sswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
