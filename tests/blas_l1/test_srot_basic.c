/* Individual test for srot_ (single float Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void srot_(int *n, float *sx, int *incx, float *sy, int *incy, float *c, float *s);

static void test_srot_basic(void) {
    TEST_SUITE("srot_ basic");

    {
        TEST_CASE("srot: x=[1,0], y=[0,1], c=0.6, s=0.8 -> x'=[0.6,0.8], y'=[-0.8,0.6]");
        int n = 2, incx = 1, incy = 1;
        float sx[2] = {1.0f, 0.0f};
        float sy[2] = {0.0f, 1.0f};
        float c = 0.6f, s = 0.8f;
        srot_(&n, sx, &incx, sy, &incy, &c, &s);
        float expx[2] = {0.6f, 0.8f};
        float expy[2] = {-0.8f, 0.6f};
        ASSERT_TRUE(compare_float_array(sx, expx, 2, 1e-5f), "x' after Givens rotation");
        ASSERT_TRUE(compare_float_array(sy, expy, 2, 1e-5f), "y' after Givens rotation");
    }

    {
        TEST_CASE("srot: identity rotation c=1, s=0 leaves x, y unchanged");
        int n = 2, incx = 1, incy = 1;
        float sx[2] = {3.0f, 4.0f};
        float sy[2] = {5.0f, 6.0f};
        float c = 1.0f, s = 0.0f;
        float expx[2] = {3.0f, 4.0f};
        float expy[2] = {5.0f, 6.0f};
        srot_(&n, sx, &incx, sy, &incy, &c, &s);
        ASSERT_TRUE(compare_float_array(sx, expx, 2, 1e-5f), "x unchanged after identity rotation");
        ASSERT_TRUE(compare_float_array(sy, expy, 2, 1e-5f), "y unchanged after identity rotation");
    }

    {
        TEST_CASE("zero length quick return preserves IEEE sentinels");
        int n = 0, incx = 1, incy = 1;
        float sx[2] = {NAN, -0.0F};
        float sy[2] = {INFINITY, -INFINITY};
        float c = 0.0F, s = 1.0F;
        float expx[2] = {NAN, -0.0F};
        float expy[2] = {INFINITY, -INFINITY};

        srot_(&n, sx, &incx, sy, &incy, &c, &s);
        ASSERT_TRUE(compare_float_array_ieee(sx, expx, 2, 0.0F), "srot zero length leaves x unchanged");
        ASSERT_TRUE(compare_float_array_ieee(sy, expy, 2, 0.0F), "srot zero length leaves y unchanged");
    }

    {
        TEST_CASE("negative strides follow reversed-start indexing");
        int n = 2, incx = -2, incy = -2;
        float sx[3] = {1.0F, 99.0F, 2.0F};
        float sy[3] = {3.0F, 77.0F, 4.0F};
        float c = 0.0F, s = 1.0F;
        float expx[3] = {3.0F, 99.0F, 4.0F};
        float expy[3] = {-1.0F, 77.0F, -2.0F};

        srot_(&n, sx, &incx, sy, &incy, &c, &s);
        ASSERT_TRUE(compare_float_array(sx, expx, 3, 1e-5F), "srot negative stride rotates reversed x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 3, 1e-5F), "srot negative stride rotates reversed y window");
    }

    {
        TEST_CASE("offset subset rotation uses only embedded windows");
        int n = 3, incx = 2, incy = 2;
        float sx[7] = {50.0F, 1.0F, 40.0F, 2.0F, 30.0F, 3.0F, 20.0F};
        float sy[7] = {60.0F, 4.0F, 70.0F, 5.0F, 80.0F, 6.0F, 90.0F};
        float c = 0.0F, s = 1.0F;
        float expx[7] = {50.0F, 4.0F, 40.0F, 5.0F, 30.0F, 6.0F, 20.0F};
        float expy[7] = {60.0F, -1.0F, 70.0F, -2.0F, 80.0F, -3.0F, 90.0F};

        srot_(&n, &sx[1], &incx, &sy[1], &incy, &c, &s);
        ASSERT_TRUE(compare_float_array(sx, expx, 7, 1e-5F), "srot offset subset rotates only embedded x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 7, 1e-5F), "srot offset subset rotates only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_srot_basic();
    print_test_summary("srot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
