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

    {
        TEST_CASE("IEEE sentinels swap exactly");
        int n = 3, incx = 1, incy = 1;
        float sx[3] = {NAN, -0.0f, INFINITY};
        float sy[3] = {-INFINITY, 0.0f, FLT_TRUE_MIN};
        float expx[3] = {-INFINITY, 0.0f, FLT_TRUE_MIN};
        float expy[3] = {NAN, -0.0f, INFINITY};

        sswap_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array_ieee(sx, expx, 3, 0.0f), "sswap IEEE x");
        ASSERT_TRUE(compare_float_array_ieee(sy, expy, 3, 0.0f), "sswap IEEE y");
    }

    {
        TEST_CASE("zero length quick return leaves vectors unchanged");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float sx[3] = {NAN, -0.0F, INFINITY};
        float sy[3] = {-INFINITY, 0.0F, FLT_TRUE_MIN};
        float expx[3] = {NAN, -0.0F, INFINITY};
        float expy[3] = {-INFINITY, 0.0F, FLT_TRUE_MIN};

        sswap_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array_ieee(sx, expx, 3, 0.0F), "sswap zero length leaves x unchanged");
        ASSERT_TRUE(compare_float_array_ieee(sy, expy, 3, 0.0F), "sswap zero length leaves y unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float sx[3] = {1.0F, 99.0F, 2.0F};
        float sy[3] = {3.0F, 77.0F, 4.0F};
        float expx[3] = {3.0F, 99.0F, 4.0F};
        float expy[3] = {1.0F, 77.0F, 2.0F};

        sswap_(&n, sx, &incx, sy, &incy);
        ASSERT_TRUE(compare_float_array(sx, expx, 3, 1e-6F), "sswap negative stride swaps reversed x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 3, 1e-6F), "sswap negative stride swaps reversed y window");
    }

    {
        TEST_CASE("offset subset swap uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        float sx[7] = {50.0F, 1.0F, 40.0F, 2.0F, 30.0F, 3.0F, 20.0F};
        float sy[7] = {60.0F, 4.0F, 70.0F, 5.0F, 80.0F, 6.0F, 90.0F};
        float expx[7] = {50.0F, 4.0F, 40.0F, 5.0F, 30.0F, 6.0F, 20.0F};
        float expy[7] = {60.0F, 1.0F, 70.0F, 2.0F, 80.0F, 3.0F, 90.0F};

        sswap_(&n, &sx[1], &incx, &sy[1], &incy);
        ASSERT_TRUE(compare_float_array(sx, expx, 7, 1e-6F), "sswap offset subset swaps only embedded x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 7, 1e-6F), "sswap offset subset swaps only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_sswap_basic();
    print_test_summary("sswap_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
