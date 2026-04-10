/* Focused tests for zrot_ - complex Givens rotation (real c, complex s)
 * Contract: zx(i) = c*zx(i) + s*zy(i)
 *           zy(i) = c*zy(i) - conj(s)*zx(i)   (old zx used in zy update) */
#include "../test_common.h"

extern void zrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c,
                  const double _Complex *s);

static double _Complex mkz(double re, double im) {
    double _Complex v = 0.0;
    __real__(v) = re;
    __imag__(v) = im;
    return v;
}

static void test_zrot_basic(void) {
    TEST_SUITE("zrot_ basic");

    TEST_CASE("Identity rotation (c=1, s=0) leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1, incy = 1;
        double _Complex zx[3] = {mkz(1, 2), mkz(3, 4), mkz(5, 6)};
        double _Complex zy[3] = {mkz(7, 8), mkz(9, 10), mkz(11, 12)};
        double c = 1.0;
        double _Complex s = mkz(0, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 1.0, 1e-12, "identity zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 2.0, 1e-12, "identity zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[0]), 7.0, 1e-12, "identity zy[0] real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 8.0, 1e-12, "identity zy[0] imag");
        ASSERT_EQ_DBL(__real__(zx[2]), 5.0, 1e-12, "identity zx[2] real");
        ASSERT_EQ_DBL(__imag__(zx[2]), 6.0, 1e-12, "identity zx[2] imag");
    }

    TEST_CASE("Swap with real s: c=0, s=(1,0) → zx=zy, zy=-zx");
    {
        int n = 2;
        int incx = 1, incy = 1;
        double _Complex zx[2] = {mkz(1, 2), mkz(3, 4)};
        double _Complex zy[2] = {mkz(5, 6), mkz(7, 8)};
        double c = 0.0;
        double _Complex s = mkz(1, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 5.0, 1e-12, "swap zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 6.0, 1e-12, "swap zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -1.0, 1e-12, "swap zy[0] real");
        ASSERT_EQ_DBL(__imag__(zy[0]), -2.0, 1e-12, "swap zy[0] imag");
        ASSERT_EQ_DBL(__real__(zx[1]), 7.0, 1e-12, "swap zx[1] real");
        ASSERT_EQ_DBL(__imag__(zx[1]), 8.0, 1e-12, "swap zx[1] imag");
        ASSERT_EQ_DBL(__real__(zy[1]), -3.0, 1e-12, "swap zy[1] real");
        ASSERT_EQ_DBL(__imag__(zy[1]), -4.0, 1e-12, "swap zy[1] imag");
    }

    TEST_CASE("Real Givens c=0.6, s=(0.8,0)");
    {
        int n = 1;
        int incx = 1, incy = 1;
        double _Complex zx[1] = {mkz(1, 0)};
        double _Complex zy[1] = {mkz(0, 0)};
        double c = 0.6;
        double _Complex s = mkz(0.8, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 0.6, 1e-12, "givens zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 0.0, 1e-12, "givens zx imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -0.8, 1e-12, "givens zy real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 0.0, 1e-12, "givens zy imag");
    }

    TEST_CASE("Purely imaginary s: conjugation matters");
    {
        /* c=0, s=(0,1), x=(1,0), y=(1,0)
         * zx_new = (0,1)*(1,0) = (0,1)
         * zy_new = -conj(0,1)*(1,0) = -(0,-1)*(1,0) = (0,1) */
        int n = 1;
        int incx = 1, incy = 1;
        double _Complex zx[1] = {mkz(1, 0)};
        double _Complex zy[1] = {mkz(1, 0)};
        double c = 0.0;
        double _Complex s = mkz(0, 1);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 0.0, 1e-12, "imag s zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 1.0, 1e-12, "imag s zx imag");
        ASSERT_EQ_DBL(__real__(zy[0]), 0.0, 1e-12, "imag s zy real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 1.0, 1e-12, "imag s zy imag");
    }

    TEST_CASE("Non-unit stride with gap elements untouched");
    {
        int n = 2;
        int incx = 2, incy = 2;
        double _Complex zx[3] = {mkz(1, 0), mkz(99, 99), mkz(2, 0)};
        double _Complex zy[3] = {mkz(3, 0), mkz(88, 88), mkz(4, 0)};
        double c = 1.0;
        double _Complex s = mkz(1, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 4.0, 1e-12, "stride zx[0]");
        ASSERT_EQ_DBL(__real__(zx[2]), 6.0, 1e-12, "stride zx[2]");
        ASSERT_EQ_DBL(__real__(zy[0]), 2.0, 1e-12, "stride zy[0]");
        ASSERT_EQ_DBL(__real__(zy[2]), 2.0, 1e-12, "stride zy[2]");
        ASSERT_EQ_DBL(__real__(zx[1]), 99.0, 1e-12, "gap zx[1]");
        ASSERT_EQ_DBL(__real__(zy[1]), 88.0, 1e-12, "gap zy[1]");
    }

    TEST_CASE("Negative stride");
    {
        int n = 2;
        int incx = -1, incy = -1;
        double _Complex zx[2] = {mkz(10, 0), mkz(20, 0)};
        double _Complex zy[2] = {mkz(30, 0), mkz(40, 0)};
        double c = 0.0;
        double _Complex s = mkz(1, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[1]), 40.0, 1e-12, "neg zx[1]");
        ASSERT_EQ_DBL(__real__(zx[0]), 30.0, 1e-12, "neg zx[0]");
        ASSERT_EQ_DBL(__real__(zy[1]), -20.0, 1e-12, "neg zy[1]");
        ASSERT_EQ_DBL(__real__(zy[0]), -10.0, 1e-12, "neg zy[0]");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1, incy = 1;
        double _Complex zx[1] = {mkz(5, 6)};
        double _Complex zy[1] = {mkz(7, 8)};
        double c = 0.0;
        double _Complex s = mkz(1, 0);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 5.0, 1e-12, "n=0 zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 6.0, 1e-12, "n=0 zx imag");
    }

    TEST_CASE("General complex s with complex vectors");
    {
        /* c=0.5, s=(0.5,0.5), x=(2,1), y=(1,-1)
         * zx_new = 0.5*(2,1) + (0.5,0.5)*(1,-1)
         *        = (1,0.5) + (0.5+0.5, -0.5+0.5) = (1,0.5)+(1,0) = (2,0.5)
         * zy_new = 0.5*(1,-1) - conj(0.5,0.5)*(2,1)
         *        = (0.5,-0.5) - (0.5,-0.5)*(2,1)
         *        = (0.5,-0.5) - (1+0.5, 0.5-1) = (0.5,-0.5)-(1.5,-0.5) = (-1,0) */
        int n = 1;
        int incx = 1, incy = 1;
        double _Complex zx[1] = {mkz(2, 1)};
        double _Complex zy[1] = {mkz(1, -1)};
        double c = 0.5;
        double _Complex s = mkz(0.5, 0.5);

        zrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 2.0, 1e-12, "general zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 0.5, 1e-12, "general zx imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -1.0, 1e-12, "general zy real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 0.0, 1e-12, "general zy imag");
    }
}

int main(void) {
    srand(42);
    test_zrot_basic();
    print_test_summary("zrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
