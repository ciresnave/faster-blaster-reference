/* Individual test for srotm_ (single float modified Givens rotation) */
#include "../test_common.h"
#include <stdio.h>

extern void srotm_(int *n, float *sx, int *incx, float *sy, int *incy, const float *param);

static void test_srotm_basic(void) {
    TEST_SUITE("srotm_ basic");

    {
        TEST_CASE("srotm: flag=-1 with identity H matrix -> x,y unchanged");
        int n = 2, incx = 1, incy = 1;
        /* param[0]=flag=-1: full H used: H=[[h11,h12],[h21,h22]]=[[1,0],[0,1]] */
        float param[5] = {-1.0f, 1.0f, 0.0f, 0.0f, 1.0f};
        float sx[2] = {1.0f, 2.0f};
        float sy[2] = {3.0f, 4.0f};
        float expx[2] = {1.0f, 2.0f};
        float expy[2] = {3.0f, 4.0f};
        srotm_(&n, sx, &incx, sy, &incy, param);
        ASSERT_TRUE(compare_float_array(sx, expx, 2, 1e-5f), "sx unchanged with identity H");
        ASSERT_TRUE(compare_float_array(sy, expy, 2, 1e-5f), "sy unchanged with identity H");
    }

    {
        TEST_CASE("srotm: flag=1 with h11=-1, h22=-1 negates both");
        /* flag=1: rescaled H: x' = h11*x + y, y' = -x + h22*y */
        int n = 1, incx = 1, incy = 1;
        float param[5] = {1.0f, -1.0f, 0.0f, 0.0f, -1.0f};
        float sx[1] = {1.0f};
        float sy[1] = {1.0f};
        srotm_(&n, sx, &incx, sy, &incy, param);
        /* x' = -1*1 + 1 = 0, y' = -1 + (-1)*1 = -2 */
        ASSERT_EQ_FLT(sx[0], 0.0f, 1e-5f, "sx[0] == 0 after srotm flag=1");
        ASSERT_EQ_FLT(sy[0], -2.0f, 1e-5f, "sy[0] == -2 after srotm flag=1");
    }

    {
        TEST_CASE("srotm: flag=0 applies stored off-diagonal terms");
        int n = 1;
        int incx = 1;
        int incy = 1;
        float param[5] = {0.0F, 0.0F, -1.0F, 2.0F, 0.0F};
        float sx[1] = {1.0F};
        float sy[1] = {3.0F};

        srotm_(&n, sx, &incx, sy, &incy, param);
        ASSERT_EQ_FLT(sx[0], 7.0F, 1e-5F, "sx[0] == 7 after srotm flag=0");
        ASSERT_EQ_FLT(sy[0], 2.0F, 1e-5F, "sy[0] == 2 after srotm flag=0");
    }

    {
        TEST_CASE("srotm: zero length quick return preserves IEEE sentinels");
        int n = 0;
        int incx = 1;
        int incy = 1;
        float param[5] = {0.0F, 0.0F, -1.0F, 2.0F, 0.0F};
        float sx[2] = {NAN, -0.0F};
        float sy[2] = {INFINITY, -INFINITY};
        float expx[2] = {NAN, -0.0F};
        float expy[2] = {INFINITY, -INFINITY};

        srotm_(&n, sx, &incx, sy, &incy, param);
        ASSERT_TRUE(compare_float_array_ieee(sx, expx, 2, 0.0F), "srotm zero length leaves x unchanged");
        ASSERT_TRUE(compare_float_array_ieee(sy, expy, 2, 0.0F), "srotm zero length leaves y unchanged");
    }

    {
        TEST_CASE("srotm: negative strides follow reversed-start indexing");
        int n = 2;
        int incx = -2;
        int incy = -2;
        float param[5] = {0.0F, 0.0F, -1.0F, 2.0F, 0.0F};
        float sx[3] = {1.0F, 99.0F, 2.0F};
        float sy[3] = {3.0F, 77.0F, 4.0F};
        float expx[3] = {7.0F, 99.0F, 10.0F};
        float expy[3] = {2.0F, 77.0F, 2.0F};

        srotm_(&n, sx, &incx, sy, &incy, param);
        ASSERT_TRUE(compare_float_array(sx, expx, 3, 1e-5F), "srotm negative stride transforms reversed x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 3, 1e-5F), "srotm negative stride transforms reversed y window");
    }

    {
        TEST_CASE("srotm: offset subset uses only embedded windows");
        int n = 3;
        int incx = 2;
        int incy = 2;
        float param[5] = {1.0F, 2.0F, 0.0F, 0.0F, 3.0F};
        float sx[7] = {50.0F, 1.0F, 40.0F, 2.0F, 30.0F, 3.0F, 20.0F};
        float sy[7] = {60.0F, 4.0F, 70.0F, 5.0F, 80.0F, 6.0F, 90.0F};
        float expx[7] = {50.0F, 6.0F, 40.0F, 9.0F, 30.0F, 12.0F, 20.0F};
        float expy[7] = {60.0F, 11.0F, 70.0F, 13.0F, 80.0F, 15.0F, 90.0F};

        srotm_(&n, &sx[1], &incx, &sy[1], &incy, param);
        ASSERT_TRUE(compare_float_array(sx, expx, 7, 1e-5F), "srotm offset subset transforms only embedded x window");
        ASSERT_TRUE(compare_float_array(sy, expy, 7, 1e-5F), "srotm offset subset transforms only embedded y window");
    }
}

int main(void) {
    srand(42);
    test_srotm_basic();
    print_test_summary("srotm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
