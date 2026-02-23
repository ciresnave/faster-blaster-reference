/* Individual test for zvec_op_ */
#include "../test_common.h"
#include <stdio.h>

extern void zvec_op_(const int *n, const double _Complex *x, const int *incx, const double _Complex *y, const int *incy,
                     double _Complex *z, const int *incz, double _Complex (*op)(double _Complex, double _Complex));

static double _Complex add_zcomplex(double _Complex a, double _Complex b) {
    return a + b;
}

static void test_zvec_op_basic(void) {
    TEST_CASE("zvec_op: n=3, z = x + y");
    {
        int n = 3, incx = 1, incy = 1, incz = 1;
        double _Complex x[3] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I, 1.0 + 1.0 * _Complex_I};
        double _Complex y[3] = {1.0 + 0.0 * _Complex_I, 0.0 + 1.0 * _Complex_I, 2.0 + 2.0 * _Complex_I};
        double _Complex z[3] = {0.0, 0.0, 0.0};
        zvec_op_(&n, x, &incx, y, &incy, z, &incz, add_zcomplex);
        ASSERT_TRUE(cabs(z[0] - (2.0 + 0.0 * _Complex_I)) < 1e-10, "zvec_op z[0] mismatch");
        ASSERT_TRUE(cabs(z[1] - (0.0 + 2.0 * _Complex_I)) < 1e-10, "zvec_op z[1] mismatch");
        ASSERT_TRUE(cabs(z[2] - (3.0 + 3.0 * _Complex_I)) < 1e-10, "zvec_op z[2] mismatch");
    }

    TEST_CASE("zvec_op: n=1");
    {
        int n = 1, incx = 1, incy = 1, incz = 1;
        double _Complex x[1] = {3.0 + 4.0 * _Complex_I};
        double _Complex y[1] = {1.0 + 1.0 * _Complex_I};
        double _Complex z[1] = {0.0};
        double _Complex expected = 4.0 + 5.0 * _Complex_I;
        zvec_op_(&n, x, &incx, y, &incy, z, &incz, add_zcomplex);
        ASSERT_TRUE(cabs(z[0] - expected) < 1e-10, "zvec_op single element mismatch");
    }

    TEST_CASE("zvec_op: n=2, add zero vectors");
    {
        int n = 2, incx = 1, incy = 1, incz = 1;
        double _Complex x[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex y[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};
        double _Complex z[2] = {9.0 + 9.0 * _Complex_I, 9.0 + 9.0 * _Complex_I};
        zvec_op_(&n, x, &incx, y, &incy, z, &incz, add_zcomplex);
        ASSERT_TRUE(cabs(z[0]) < 1e-10, "zvec_op add zeros z[0]=0");
        ASSERT_TRUE(cabs(z[1]) < 1e-10, "zvec_op add zeros z[1]=0");
    }
}

int main(void) {
    test_zvec_op_basic();
    print_test_summary("zvec_op_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
