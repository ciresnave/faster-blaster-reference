/* Focused tests for zdrot_ - real plane rotation on complex double vectors */
#include "../test_common.h"

extern void zdrot_(int *n, double _Complex *zx, int *incx, double _Complex *zy, int *incy, const double *c,
                   const double *s);

static double _Complex mkz(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zdrot_basic(void) {
    TEST_SUITE("zdrot_ basic");

    TEST_CASE("Identity rotation leaves vectors unchanged");
    {
        int n = 3;
        int incx = 1;
        int incy = 1;
        double _Complex zx[3] = {mkz(1.0, 2.0), mkz(3.0, 4.0), mkz(5.0, 6.0)};
        double _Complex zy[3] = {mkz(7.0, 8.0), mkz(9.0, 10.0), mkz(11.0, 12.0)};
        double c = 1.0;
        double s = 0.0;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 1.0, 1.0e-12, "identity zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 2.0, 1.0e-12, "identity zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[2]), 11.0, 1.0e-12, "identity zy[2] real");
        ASSERT_EQ_DBL(__imag__(zy[2]), 12.0, 1.0e-12, "identity zy[2] imag");
    }

    TEST_CASE("c=0 and s=1 swaps x into y with sign change");
    {
        int n = 2;
        int incx = 1;
        int incy = 1;
        double _Complex zx[2] = {mkz(1.0, 2.0), mkz(3.0, 4.0)};
        double _Complex zy[2] = {mkz(5.0, 6.0), mkz(7.0, 8.0)};
        double c = 0.0;
        double s = 1.0;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 5.0, 1.0e-12, "swap zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 6.0, 1.0e-12, "swap zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -1.0, 1.0e-12, "swap zy[0] real");
        ASSERT_EQ_DBL(__imag__(zy[0]), -2.0, 1.0e-12, "swap zy[0] imag");
        ASSERT_EQ_DBL(__real__(zx[1]), 7.0, 1.0e-12, "swap zx[1] real");
        ASSERT_EQ_DBL(__imag__(zx[1]), 8.0, 1.0e-12, "swap zx[1] imag");
        ASSERT_EQ_DBL(__real__(zy[1]), -3.0, 1.0e-12, "swap zy[1] real");
        ASSERT_EQ_DBL(__imag__(zy[1]), -4.0, 1.0e-12, "swap zy[1] imag");
    }

    TEST_CASE("General real Givens rotation preserves complex parts elementwise");
    {
        int n = 1;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {mkz(2.0, 1.0)};
        double _Complex zy[1] = {mkz(1.0, -1.0)};
        double c = 0.6;
        double s = 0.8;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 2.0, 1.0e-12, "general zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), -0.2, 1.0e-12, "general zx imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -1.0, 1.0e-12, "general zy real");
        ASSERT_EQ_DBL(__imag__(zy[0]), -1.4, 1.0e-12, "general zy imag");
    }

    TEST_CASE("Non-unit stride leaves gap elements untouched");
    {
        int n = 2;
        int incx = 2;
        int incy = 2;
        double _Complex zx[3] = {mkz(1.0, 1.0), mkz(99.0, 99.0), mkz(2.0, -1.0)};
        double _Complex zy[3] = {mkz(3.0, 2.0), mkz(88.0, 88.0), mkz(4.0, -2.0)};
        double c = 1.0;
        double s = 1.0;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 4.0, 1.0e-12, "stride zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 3.0, 1.0e-12, "stride zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[0]), 2.0, 1.0e-12, "stride zy[0] real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 1.0, 1.0e-12, "stride zy[0] imag");
        ASSERT_EQ_DBL(__real__(zx[2]), 6.0, 1.0e-12, "stride zx[2] real");
        ASSERT_EQ_DBL(__imag__(zx[2]), -3.0, 1.0e-12, "stride zx[2] imag");
        ASSERT_EQ_DBL(__real__(zy[2]), 2.0, 1.0e-12, "stride zy[2] real");
        ASSERT_EQ_DBL(__imag__(zy[2]), -1.0, 1.0e-12, "stride zy[2] imag");
        ASSERT_EQ_DBL(__real__(zx[1]), 99.0, 1.0e-12, "gap zx[1] real");
        ASSERT_EQ_DBL(__real__(zy[1]), 88.0, 1.0e-12, "gap zy[1] real");
    }

    TEST_CASE("Negative stride follows BLAS starting offsets");
    {
        int n = 2;
        int incx = -1;
        int incy = -1;
        double _Complex zx[2] = {mkz(10.0, 1.0), mkz(20.0, 2.0)};
        double _Complex zy[2] = {mkz(30.0, 3.0), mkz(40.0, 4.0)};
        double c = 0.0;
        double s = 1.0;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[1]), 40.0, 1.0e-12, "neg zx[1] real");
        ASSERT_EQ_DBL(__imag__(zx[1]), 4.0, 1.0e-12, "neg zx[1] imag");
        ASSERT_EQ_DBL(__real__(zy[1]), -20.0, 1.0e-12, "neg zy[1] real");
        ASSERT_EQ_DBL(__imag__(zy[1]), -2.0, 1.0e-12, "neg zy[1] imag");
        ASSERT_EQ_DBL(__real__(zx[0]), 30.0, 1.0e-12, "neg zx[0] real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 3.0, 1.0e-12, "neg zx[0] imag");
        ASSERT_EQ_DBL(__real__(zy[0]), -10.0, 1.0e-12, "neg zy[0] real");
        ASSERT_EQ_DBL(__imag__(zy[0]), -1.0, 1.0e-12, "neg zy[0] imag");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = 1;
        int incy = 1;
        double _Complex zx[1] = {mkz(5.0, 6.0)};
        double _Complex zy[1] = {mkz(7.0, 8.0)};
        double c = 0.0;
        double s = 1.0;

        zdrot_(&n, zx, &incx, zy, &incy, &c, &s);

        ASSERT_EQ_DBL(__real__(zx[0]), 5.0, 1.0e-12, "n=0 zx real");
        ASSERT_EQ_DBL(__imag__(zx[0]), 6.0, 1.0e-12, "n=0 zx imag");
        ASSERT_EQ_DBL(__real__(zy[0]), 7.0, 1.0e-12, "n=0 zy real");
        ASSERT_EQ_DBL(__imag__(zy[0]), 8.0, 1.0e-12, "n=0 zy imag");
    }
}

int main(void) {
    srand(42);
    test_zdrot_basic();
    print_test_summary("zdrot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
