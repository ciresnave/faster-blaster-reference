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
}

int main(void) {
    srand(42);
    test_srot_basic();
    print_test_summary("srot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
