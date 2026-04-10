/* Focused tests for zlacrt_ - apply plane rotation to complex double vectors */
#include "../test_common.h"

extern void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy, double _Complex *c,
                    double _Complex *s);

static double _Complex mkz(double re, double im) {
    double _Complex v = 0.0;
    __real__(v) = re;
    __imag__(v) = im;
    return v;
}

static void test_zlacrt_basic(void) {
    TEST_SUITE("zlacrt_ basic");

    /* LACRT contract:
     *   cx(i) <- c*cx(i) + s*cy(i)
     *   cy(i) <- c*cy(i) - s*cx(i)    (old cx(i) used in cy update)
     */

    TEST_CASE("Identity rotation (c=1, s=0) leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1, incy = 1;
        double _Complex cx[3] = {mkz(1, 2), mkz(3, 4), mkz(5, 6)};
        double _Complex cy[3] = {mkz(7, 8), mkz(9, 10), mkz(11, 12)};
        double _Complex c = mkz(1, 0);
        double _Complex s = mkz(0, 0);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 1.0, 1e-12, "identity cx[0] real");
        ASSERT_EQ_DBL(__imag__(cx[0]), 2.0, 1e-12, "identity cx[0] imag");
        ASSERT_EQ_DBL(__real__(cy[0]), 7.0, 1e-12, "identity cy[0] real");
        ASSERT_EQ_DBL(__imag__(cy[0]), 8.0, 1e-12, "identity cy[0] imag");
        ASSERT_EQ_DBL(__real__(cx[2]), 5.0, 1e-12, "identity cx[2] real");
        ASSERT_EQ_DBL(__imag__(cx[2]), 6.0, 1e-12, "identity cx[2] imag");
        ASSERT_EQ_DBL(__real__(cy[2]), 11.0, 1e-12, "identity cy[2] real");
        ASSERT_EQ_DBL(__imag__(cy[2]), 12.0, 1e-12, "identity cy[2] imag");
    }

    TEST_CASE("Swap rotation (c=0, s=1) swaps and negates");
    {
        /* cx_new = 0*cx + 1*cy = cy
         * cy_new = 0*cy - 1*cx = -cx */
        int n = 2;
        int incx = 1, incy = 1;
        double _Complex cx[2] = {mkz(1, 0), mkz(3, 0)};
        double _Complex cy[2] = {mkz(2, 0), mkz(4, 0)};
        double _Complex c = mkz(0, 0);
        double _Complex s = mkz(1, 0);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 2.0, 1e-12, "swap cx[0] real");
        ASSERT_EQ_DBL(__real__(cx[1]), 4.0, 1e-12, "swap cx[1] real");
        ASSERT_EQ_DBL(__real__(cy[0]), -1.0, 1e-12, "swap cy[0] real");
        ASSERT_EQ_DBL(__real__(cy[1]), -3.0, 1e-12, "swap cy[1] real");
    }

    TEST_CASE("Complex c and s (general rotation)");
    {
        /* c = (0.6,0.8), s = (0,1), x = (1,0), y = (0,1)
         * cx_new = (0.6,0.8)*(1,0) + (0,1)*(0,1) = (0.6,0.8)+(-1,0) = (-0.4,0.8)
         * cy_new = (0.6,0.8)*(0,1) - (0,1)*(1,0) = (-0.8,0.6)-(0,1) = (-0.8,-0.4) */
        int n = 1;
        int incx = 1, incy = 1;
        double _Complex cx[1] = {mkz(1, 0)};
        double _Complex cy[1] = {mkz(0, 1)};
        double _Complex c = mkz(0.6, 0.8);
        double _Complex s = mkz(0, 1);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), -0.4, 1e-12, "general cx real");
        ASSERT_EQ_DBL(__imag__(cx[0]), 0.8, 1e-12, "general cx imag");
        ASSERT_EQ_DBL(__real__(cy[0]), -0.8, 1e-12, "general cy real");
        ASSERT_EQ_DBL(__imag__(cy[0]), -0.4, 1e-12, "general cy imag");
    }

    TEST_CASE("Non-unit positive stride");
    {
        int n = 2;
        int incx = 2, incy = 3;
        double _Complex cx[3] = {mkz(1, 0), mkz(99, 99), mkz(2, 0)};
        double _Complex cy[4] = {mkz(10, 0), mkz(88, 88), mkz(77, 77), mkz(20, 0)};
        double _Complex c = mkz(1, 0);
        double _Complex s = mkz(1, 0);

        /* cx_new[0] = 1+10 = 11, cy_new[0] = 10-1 = 9
         * cx_new[2] = 2+20 = 22, cy_new[3] = 20-2 = 18 */
        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 11.0, 1e-12, "stride cx[0]");
        ASSERT_EQ_DBL(__real__(cx[2]), 22.0, 1e-12, "stride cx[2]");
        ASSERT_EQ_DBL(__real__(cy[0]), 9.0, 1e-12, "stride cy[0]");
        ASSERT_EQ_DBL(__real__(cy[3]), 18.0, 1e-12, "stride cy[3]");
        /* gap elements unchanged */
        ASSERT_EQ_DBL(__real__(cx[1]), 99.0, 1e-12, "stride gap cx[1]");
        ASSERT_EQ_DBL(__real__(cy[1]), 88.0, 1e-12, "stride gap cy[1]");
        ASSERT_EQ_DBL(__real__(cy[2]), 77.0, 1e-12, "stride gap cy[2]");
    }

    TEST_CASE("Negative stride uses LAPACK starting offset");
    {
        /* n=2, incx=-1: ix starts at (1-2)*(-1) = 1
         * c=0, s=1:
         *   i=0: ix=1,iy=1: cx[1]_new=cy[1]=40, cy[1]_new=-cx[1]=-20
         *   i=1: ix=0,iy=0: cx[0]_new=cy[0]=30, cy[0]_new=-cx[0]=-10 */
        int n = 2;
        int incx = -1, incy = -1;
        double _Complex cx[2] = {mkz(10, 0), mkz(20, 0)};
        double _Complex cy[2] = {mkz(30, 0), mkz(40, 0)};
        double _Complex c = mkz(0, 0);
        double _Complex s = mkz(1, 0);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[1]), 40.0, 1e-12, "neg stride cx[1]");
        ASSERT_EQ_DBL(__real__(cx[0]), 30.0, 1e-12, "neg stride cx[0]");
        ASSERT_EQ_DBL(__real__(cy[1]), -20.0, 1e-12, "neg stride cy[1]");
        ASSERT_EQ_DBL(__real__(cy[0]), -10.0, 1e-12, "neg stride cy[0]");
    }

    TEST_CASE("Mixed positive and negative increments");
    {
        int n = 2;
        int incx = 1, incy = -1;
        double _Complex cx[2] = {mkz(1, 0), mkz(2, 0)};
        double _Complex cy[2] = {mkz(3, 0), mkz(4, 0)};
        double _Complex c = mkz(1, 0);
        double _Complex s = mkz(0, 0);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 1.0, 1e-12, "mixed cx[0]");
        ASSERT_EQ_DBL(__real__(cx[1]), 2.0, 1e-12, "mixed cx[1]");
        ASSERT_EQ_DBL(__real__(cy[0]), 3.0, 1e-12, "mixed cy[0]");
        ASSERT_EQ_DBL(__real__(cy[1]), 4.0, 1e-12, "mixed cy[1]");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1, incy = 1;
        double _Complex cx[1] = {mkz(5, 6)};
        double _Complex cy[1] = {mkz(7, 8)};
        double _Complex c = mkz(0, 0);
        double _Complex s = mkz(1, 0);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 5.0, 1e-12, "n=0 cx unchanged real");
        ASSERT_EQ_DBL(__imag__(cx[0]), 6.0, 1e-12, "n=0 cx unchanged imag");
        ASSERT_EQ_DBL(__real__(cy[0]), 7.0, 1e-12, "n=0 cy unchanged real");
        ASSERT_EQ_DBL(__imag__(cy[0]), 8.0, 1e-12, "n=0 cy unchanged imag");
    }

    TEST_CASE("Purely imaginary c and s");
    {
        /* c=(0,1), s=(0,1), x=(1,0), y=(1,0)
         * cx_new = (0,1)*(1,0) + (0,1)*(1,0) = (0,1)+(0,1) = (0,2)
         * cy_new = (0,1)*(1,0) - (0,1)*(1,0) = (0,1)-(0,1) = (0,0) */
        int n = 1;
        int incx = 1, incy = 1;
        double _Complex cx[1] = {mkz(1, 0)};
        double _Complex cy[1] = {mkz(1, 0)};
        double _Complex c = mkz(0, 1);
        double _Complex s = mkz(0, 1);

        zlacrt_(&n, cx, &incx, cy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(cx[0]), 0.0, 1e-12, "imag cs cx real");
        ASSERT_EQ_DBL(__imag__(cx[0]), 2.0, 1e-12, "imag cs cx imag");
        ASSERT_EQ_DBL(__real__(cy[0]), 0.0, 1e-12, "imag cs cy real");
        ASSERT_EQ_DBL(__imag__(cy[0]), 0.0, 1e-12, "imag cs cy imag");
    }
}

int main(void) {
    srand(42);
    test_zlacrt_basic();
    print_test_summary("zlacrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
