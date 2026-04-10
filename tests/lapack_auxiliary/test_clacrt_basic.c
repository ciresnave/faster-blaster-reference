/* Focused tests for clacrt_ - apply plane rotation to complex single vectors */
#include "../test_common.h"

extern void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
                    float _Complex *s);

static float _Complex mkc(float re, float im) {
    float _Complex v = 0.0F;
    __real__(v) = re;
    __imag__(v) = im;
    return v;
}

static void test_clacrt_basic(void) {
    TEST_SUITE("clacrt_ basic");

    /* LACRT contract:
     *   cx(i) <- c*cx(i) + s*cy(i)
     *   cy(i) <- c*cy(i) - s*cx(i)    (old cx(i) used in cy update)
     */

    TEST_CASE("Identity rotation (c=1, s=0) leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1, incy = 1;
        float _Complex cx[3] = {mkc(1, 2), mkc(3, 4), mkc(5, 6)};
        float _Complex cy[3] = {mkc(7, 8), mkc(9, 10), mkc(11, 12)};
        float _Complex c = mkc(1, 0);
        float _Complex s = mkc(0, 0);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 1.0F, 1e-6F, "identity cx[0] real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 2.0F, 1e-6F, "identity cx[0] imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 7.0F, 1e-6F, "identity cy[0] real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 8.0F, 1e-6F, "identity cy[0] imag");
        ASSERT_EQ_FLT(__real__(cx[2]), 5.0F, 1e-6F, "identity cx[2] real");
        ASSERT_EQ_FLT(__imag__(cx[2]), 6.0F, 1e-6F, "identity cx[2] imag");
        ASSERT_EQ_FLT(__real__(cy[2]), 11.0F, 1e-6F, "identity cy[2] real");
        ASSERT_EQ_FLT(__imag__(cy[2]), 12.0F, 1e-6F, "identity cy[2] imag");
    }

    TEST_CASE("Swap rotation (c=0, s=1) swaps and negates");
    {
        /* cx_new = 0*cx + 1*cy = cy
         * cy_new = 0*cy - 1*cx = -cx */
        int n = 2;
        int incx = 1, incy = 1;
        float _Complex cx[2] = {mkc(1, 0), mkc(3, 0)};
        float _Complex cy[2] = {mkc(2, 0), mkc(4, 0)};
        float _Complex c = mkc(0, 0);
        float _Complex s = mkc(1, 0);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 2.0F, 1e-6F, "swap cx[0] real");
        ASSERT_EQ_FLT(__real__(cx[1]), 4.0F, 1e-6F, "swap cx[1] real");
        ASSERT_EQ_FLT(__real__(cy[0]), -1.0F, 1e-6F, "swap cy[0] real");
        ASSERT_EQ_FLT(__real__(cy[1]), -3.0F, 1e-6F, "swap cy[1] real");
    }

    TEST_CASE("Complex c and s (general rotation)");
    {
        /* c = (0.6,0.8), s = (0,1), x = (1,0), y = (0,1)
         * cx_new = (0.6,0.8)*(1,0) + (0,1)*(0,1) = (0.6,0.8)+(-1,0) = (-0.4,0.8)
         * cy_new = (0.6,0.8)*(0,1) - (0,1)*(1,0) = (-0.8,0.6)-(0,1) = (-0.8,-0.4) */
        int n = 1;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(1, 0)};
        float _Complex cy[1] = {mkc(0, 1)};
        float _Complex c = mkc(0.6F, 0.8F);
        float _Complex s = mkc(0, 1);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), -0.4F, 1e-5F, "general cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 0.8F, 1e-5F, "general cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), -0.8F, 1e-5F, "general cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), -0.4F, 1e-5F, "general cy imag");
    }

    TEST_CASE("Non-unit positive stride");
    {
        int n = 2;
        int incx = 2, incy = 3;
        float _Complex cx[3] = {mkc(1, 0), mkc(99, 99), mkc(2, 0)};
        float _Complex cy[4] = {mkc(10, 0), mkc(88, 88), mkc(77, 77), mkc(20, 0)};
        float _Complex c = mkc(1, 0);
        float _Complex s = mkc(1, 0);

        /* cx_new[0] = 1*1 + 1*10 = 11,  cy_new[0] = 1*10 - 1*1 = 9
         * cx_new[2] = 1*2 + 1*20 = 22,  cy_new[3] = 1*20 - 1*2 = 18 */
        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 11.0F, 1e-6F, "stride cx[0]");
        ASSERT_EQ_FLT(__real__(cx[2]), 22.0F, 1e-6F, "stride cx[2]");
        ASSERT_EQ_FLT(__real__(cy[0]), 9.0F, 1e-6F, "stride cy[0]");
        ASSERT_EQ_FLT(__real__(cy[3]), 18.0F, 1e-6F, "stride cy[3]");
        /* gap elements unchanged */
        ASSERT_EQ_FLT(__real__(cx[1]), 99.0F, 1e-6F, "stride gap cx[1]");
        ASSERT_EQ_FLT(__real__(cy[1]), 88.0F, 1e-6F, "stride gap cy[1]");
        ASSERT_EQ_FLT(__real__(cy[2]), 77.0F, 1e-6F, "stride gap cy[2]");
    }

    TEST_CASE("Negative stride uses LAPACK starting offset");
    {
        /* n=2, incx=-1: ix starts at (1-2)*(-1) = 1
         * n=2, incy=-1: iy starts at (1-2)*(-1) = 1
         * c=0, s=1:
         *   i=0: ix=1,iy=1: cx[1]_new=cy[1]=40, cy[1]_new=-cx[1]=-20
         *   i=1: ix=0,iy=0: cx[0]_new=cy[0]=30, cy[0]_new=-cx[0]=-10 */
        int n = 2;
        int incx = -1, incy = -1;
        float _Complex cx[2] = {mkc(10, 0), mkc(20, 0)};
        float _Complex cy[2] = {mkc(30, 0), mkc(40, 0)};
        float _Complex c = mkc(0, 0);
        float _Complex s = mkc(1, 0);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[1]), 40.0F, 1e-6F, "neg stride cx[1]");
        ASSERT_EQ_FLT(__real__(cx[0]), 30.0F, 1e-6F, "neg stride cx[0]");
        ASSERT_EQ_FLT(__real__(cy[1]), -20.0F, 1e-6F, "neg stride cy[1]");
        ASSERT_EQ_FLT(__real__(cy[0]), -10.0F, 1e-6F, "neg stride cy[0]");
    }

    TEST_CASE("Mixed positive and negative increments");
    {
        /* incx=1, incy=-1: iy starts at (1-2)*(-1) = 1
         * c=1, s=0 → identity
         *   i=0: ix=0, iy=1 → unchanged
         *   i=1: ix=1, iy=0 → unchanged */
        int n = 2;
        int incx = 1, incy = -1;
        float _Complex cx[2] = {mkc(1, 0), mkc(2, 0)};
        float _Complex cy[2] = {mkc(3, 0), mkc(4, 0)};
        float _Complex c = mkc(1, 0);
        float _Complex s = mkc(0, 0);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 1.0F, 1e-6F, "mixed cx[0]");
        ASSERT_EQ_FLT(__real__(cx[1]), 2.0F, 1e-6F, "mixed cx[1]");
        ASSERT_EQ_FLT(__real__(cy[0]), 3.0F, 1e-6F, "mixed cy[0]");
        ASSERT_EQ_FLT(__real__(cy[1]), 4.0F, 1e-6F, "mixed cy[1]");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(5, 6)};
        float _Complex cy[1] = {mkc(7, 8)};
        float _Complex c = mkc(0, 0);
        float _Complex s = mkc(1, 0);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 5.0F, 1e-6F, "n=0 cx unchanged real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 6.0F, 1e-6F, "n=0 cx unchanged imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 7.0F, 1e-6F, "n=0 cy unchanged real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 8.0F, 1e-6F, "n=0 cy unchanged imag");
    }

    TEST_CASE("Purely imaginary c and s");
    {
        /* c=(0,1), s=(0,1), x=(1,0), y=(1,0)
         * cx_new = (0,1)*(1,0) + (0,1)*(1,0) = (0,1)+(0,1) = (0,2)
         * cy_new = (0,1)*(1,0) - (0,1)*(1,0) = (0,1)-(0,1) = (0,0) */
        int n = 1;
        int incx = 1, incy = 1;
        float _Complex cx[1] = {mkc(1, 0)};
        float _Complex cy[1] = {mkc(1, 0)};
        float _Complex c = mkc(0, 1);
        float _Complex s = mkc(0, 1);

        clacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_FLT(__real__(cx[0]), 0.0F, 1e-6F, "imag cs cx real");
        ASSERT_EQ_FLT(__imag__(cx[0]), 2.0F, 1e-6F, "imag cs cx imag");
        ASSERT_EQ_FLT(__real__(cy[0]), 0.0F, 1e-6F, "imag cs cy real");
        ASSERT_EQ_FLT(__imag__(cy[0]), 0.0F, 1e-6F, "imag cs cy imag");
    }
}

int main(void) {
    srand(42);
    test_clacrt_basic();
    print_test_summary("clacrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
