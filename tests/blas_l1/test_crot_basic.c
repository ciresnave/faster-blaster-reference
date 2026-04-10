/* Focused tests for crot_ - complex Givens rotation (real c, complex s)
 * Contract: cx(i) = c*cx(i) + s*cy(i)
 *           cy(i) = c*cy(i) - conj(s)*cx(i)   (old cx used in cy update) */
#include "../test_common.h"

extern void crot_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, const float *c,
                  const float _Complex *s);

static float _Complex mkc(float re, float im) {
    float _Complex v = 0.0F;
    __real__(v) = re;
    __imag__(v) = im;
    return v;
}

static void test_crot_basic(void) {
    TEST_SUITE("crot_ basic");

    TEST_CASE("Identity rotation (c=1, s=0) leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1, incy = 1;
        float _Complex cx[3] = {mkc(1, 2), mkc(3, 4), mkc(5, 6)};
        float _Complex cy[3] = {mkc(7, 8), mkc(9, 10), mkc(11, 12)};
        float c = 1.0F;
        float _Complex s = mkc(0, 0);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 1.0F, 1e-6F, "identity cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 2.0F, 1e-6F, "identity cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 7.0F, 1e-6F, "identity cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 8.0F, 1e-6F, "identity cy[0] imag");
        ASSERT_EQ_FLT(__real__(cx[2]), 5.0F, 1e-6F, "identity cx[2] real");
        ASSERT_EQ_FLT(__imag__(cx[2]), 6.0F, 1e-6F, "identity cx[2] imag");
    }

    TEST_CASE("Swap with real s: c=0, s=(1,0) → cx=cy, cy=-cx");
    {
        /* cx_new = 0*cx + (1,0)*cy = cy
         * cy_new = 0*cy - conj(1,0)*cx = -cx */
        int n = 2;
        int incx = 1, incy = 1;
        float _Complex cx[2] = {mkc(1, 2), mkc(3, 4)};
        float _Complex cy[2] = {mkc(5, 6), mkc(7, 8)};
        float c = 0.0F;
        float _Complex s = mkc(1, 0);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 5.0F, 1e-6F, "swap cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 6.0F, 1e-6F, "swap cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -1.0F, 1e-6F, "swap cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), -2.0F, 1e-6F, "swap cy[0] imag");
        ASSERT_EQ_FLT(__real__(cx[1]), 7.0F, 1e-6F, "swap cx[1] real");
        ASSERT_EQ_FLT(__imag__(cx[1]), 8.0F, 1e-6F, "swap cx[1] imag");
        ASSERT_EQ_FLT(__real__(cy[1]), -3.0F, 1e-6F, "swap cy[1] real");
        ASSERT_EQ_FLT(__imag__(cy[1]), -4.0F, 1e-6F, "swap cy[1] imag");
    }

    TEST_CASE("Real Givens c=0.6, s=(0.8,0)");
    {
        /* For x=(1,0), y=(0,0):
         * cx_new = 0.6*(1,0) + (0.8,0)*(0,0) = (0.6, 0)
         * cy_new = 0.6*(0,0) - conj(0.8,0)*(1,0) = (-0.8, 0) */
        int n = 1;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(1, 0)};
        float _Complex cy[1] = {mkc(0, 0)};
        float c = 0.6F;
        float _Complex s = mkc(0.8F, 0);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 0.6F, 1e-5F, "givens cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 0.0F, 1e-5F, "givens cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -0.8F, 1e-5F, "givens cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 0.0F, 1e-5F, "givens cy imag");
    }

    TEST_CASE("Purely imaginary s: conjugation matters");
    {
        /* c=0, s=(0,1), x=(1,0), y=(1,0)
         * cx_new = 0*(1,0) + (0,1)*(1,0) = (0,1)
         * cy_new = 0*(1,0) - conj(0,1)*(1,0) = -(0,-1)*(1,0) = (0,1)
         * Note: conj(0,1) = (0,-1), so -conj(s)*x = -(0,-1) = (0,1) */
        int n = 1;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(1, 0)};
        float _Complex cy[1] = {mkc(1, 0)};
        float c = 0.0F;
        float _Complex s = mkc(0, 1);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 0.0F, 1e-6F, "imag s cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 1.0F, 1e-6F, "imag s cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 0.0F, 1e-6F, "imag s cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 1.0F, 1e-6F, "imag s cy imag");
    }

    TEST_CASE("Non-unit stride with gap elements untouched");
    {
        int n = 2;
        int incx = 2, incy = 2;
        float _Complex cx[3] = {mkc(1, 0), mkc(99, 99), mkc(2, 0)};
        float _Complex cy[3] = {mkc(3, 0), mkc(88, 88), mkc(4, 0)};
        float c = 1.0F;
        float _Complex s = mkc(1, 0);

        /* cx_new[0] = 1*1+1*3 = 4, cy_new[0] = 1*3-1*1 = 2
         * cx_new[2] = 1*2+1*4 = 6, cy_new[2] = 1*4-1*2 = 2 */
        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 4.0F, 1e-6F, "stride cx[0]");
        ASSERT_EQ_FLT(__real__(cx[2]), 6.0F, 1e-6F, "stride cx[2]");
        ASSERT_EQ_FLT(__real__(cy[0]), 2.0F, 1e-6F, "stride cy[0]");
        ASSERT_EQ_FLT(__real__(cy[2]), 2.0F, 1e-6F, "stride cy[2]");
        ASSERT_EQ_FLT(__real__(cx[1]), 99.0F, 1e-6F, "gap cx[1]");
        ASSERT_EQ_FLT(__real__(cy[1]), 88.0F, 1e-6F, "gap cy[1]");
    }

    TEST_CASE("Negative stride");
    {
        /* n=2, incx=-1: ix starts at (1-2)*(-1) = 1
         * c=0, s=(1,0):
         *   i=0: ix=1,iy=1: cx[1]_new=cy[1], cy[1]_new=-cx[1]
         *   i=1: ix=0,iy=0: cx[0]_new=cy[0], cy[0]_new=-cx[0] */
        int n = 2;
        int incx = -1, incy = -1;
        float _Complex cx[2] = {mkc(10, 0), mkc(20, 0)};
        float _Complex cy[2] = {mkc(30, 0), mkc(40, 0)};
        float c = 0.0F;
        float _Complex s = mkc(1, 0);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[1]), 40.0F, 1e-6F, "neg cx[1]");
        ASSERT_EQ_FLT(__real__(cx[0]), 30.0F, 1e-6F, "neg cx[0]");
        ASSERT_EQ_FLT(__real__(cy[1]), -20.0F, 1e-6F, "neg cy[1]");
        ASSERT_EQ_FLT(__real__(cy[0]), -10.0F, 1e-6F, "neg cy[0]");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(5, 6)};
        float _Complex cy[1] = {mkc(7, 8)};
        float c = 0.0F;
        float _Complex s = mkc(1, 0);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 5.0F, 1e-6F, "n=0 cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 6.0F, 1e-6F, "n=0 cx imag");
    }

    TEST_CASE("General complex s with complex vectors");
    {
        /* c=0.5, s=(0.5, 0.5), x=(2, 1), y=(1, -1)
         * cx_new = 0.5*(2,1) + (0.5,0.5)*(1,-1)
         *        = (1, 0.5) + (0.5*1 - 0.5*(-1), 0.5*1 + 0.5*(-1))
         *        = (1, 0.5) + (1, 0)
         *        = (2, 0.5)
         * cy_new = 0.5*(1,-1) - conj(0.5,0.5)*(2,1)
         *        = (0.5, -0.5) - (0.5,-0.5)*(2,1)
         *        = (0.5, -0.5) - (0.5*2-(-0.5)*1, 0.5*1+(-0.5)*2)
         *        = (0.5, -0.5) - (1.5, -0.5)
         *        = (-1, 0) */
        int n = 1;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(2, 1)};
        float _Complex cy[1] = {mkc(1, -1)};
        float c = 0.5F;
        float _Complex s = mkc(0.5F, 0.5F);

        crot_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 2.0F, 1e-5F, "general cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 0.5F, 1e-5F, "general cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -1.0F, 1e-5F, "general cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 0.0F, 1e-5F, "general cy imag");
    }
}

int main(void) {
    srand(42);
    test_crot_basic();
    print_test_summary("crot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
