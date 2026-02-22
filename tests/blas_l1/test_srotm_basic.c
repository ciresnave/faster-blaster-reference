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
}

int main(void) {
    srand(42);
    test_srotm_basic();
    print_test_summary("srotm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
