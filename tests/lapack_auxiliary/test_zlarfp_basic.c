/* Tests for zlarfp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarfp_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau);

static void test_zlarfp_basic(void) {
    TEST_SUITE("zlarfp_ basic");

    TEST_CASE("n=0 returns tau zero");
    {
        int n = 0;
        int incx = 1;
        double _Complex alpha = 3.0 + (4.0 * _Complex_I);
        double _Complex x[1] = {5.0 + (6.0 * _Complex_I)};
        double _Complex tau = -1.0 + (2.0 * _Complex_I);

        zlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 3.0, 1.0e-12, "zlarfp n=0 alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 4.0, 1.0e-12, "zlarfp n=0 alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 5.0, 1.0e-12, "zlarfp n=0 x real");
        ASSERT_EQ_DBL(cimag(x[0]), 6.0, 1.0e-12, "zlarfp n=0 x imag");
        ASSERT_EQ_DBL(creal(tau), 0.0, 1.0e-12, "zlarfp n=0 tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfp n=0 tau imag");
    }

    TEST_CASE("Negative real alpha flips sign with tau two");
    {
        int n = 1;
        int incx = 1;
        double _Complex alpha = -2.5 + (0.0 * _Complex_I);
        double _Complex x[1] = {7.0 + (1.0 * _Complex_I)};
        double _Complex tau = -1.0 + (0.5 * _Complex_I);

        zlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 2.5, 1.0e-12, "zlarfp negative trivial alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfp negative trivial alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 7.0, 1.0e-12, "zlarfp negative trivial x real");
        ASSERT_EQ_DBL(cimag(x[0]), 1.0, 1.0e-12, "zlarfp negative trivial x imag");
        ASSERT_EQ_DBL(creal(tau), 2.0, 1.0e-12, "zlarfp negative trivial tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfp negative trivial tau imag");
    }

    TEST_CASE("Complex alpha with zero tail becomes real beta");
    {
        int n = 2;
        int incx = 1;
        double _Complex alpha = 1.0 + (1.0 * _Complex_I);
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 1.4142135623730951, 1.0e-12, "zlarfp complex alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfp complex alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 0.0, 1.0e-12, "zlarfp complex alpha x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfp complex alpha x imag");
        ASSERT_EQ_DBL(creal(tau), 0.2928932188134525, 1.0e-12, "zlarfp complex alpha tau real");
        ASSERT_EQ_DBL(cimag(tau), -0.7071067811865475, 1.0e-12, "zlarfp complex alpha tau imag");
    }

    TEST_CASE("Basic real-valued reflector produces nonnegative beta");
    {
        int n = 2;
        int incx = 1;
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex x[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 1.4142135623730951, 1.0e-12, "zlarfp basic alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfp basic alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), -2.4142135623730951, 1.0e-12, "zlarfp basic x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfp basic x imag");
        ASSERT_EQ_DBL(creal(tau), 0.2928932188134525, 1.0e-12, "zlarfp basic tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfp basic tau imag");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex x[4] = {1.0 + (0.0 * _Complex_I), 9.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                8.0 + (2.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 3.0, 1.0e-12, "zlarfp stride alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfp stride alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), -1.0, 1.0e-12, "zlarfp stride x0 real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfp stride x0 imag");
        ASSERT_EQ_DBL(creal(x[2]), -2.0, 1.0e-12, "zlarfp stride x2 real");
        ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1.0e-12, "zlarfp stride x2 imag");
        ASSERT_EQ_DBL(creal(x[1]), 9.0, 1.0e-12, "zlarfp stride unused x1 real");
        ASSERT_EQ_DBL(cimag(x[1]), 1.0, 1.0e-12, "zlarfp stride unused x1 imag");
        ASSERT_EQ_DBL(creal(x[3]), 8.0, 1.0e-12, "zlarfp stride unused x3 real");
        ASSERT_EQ_DBL(cimag(x[3]), 2.0, 1.0e-12, "zlarfp stride unused x3 imag");
        ASSERT_EQ_DBL(creal(tau), 0.3333333333333333, 1.0e-12, "zlarfp stride tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfp stride tau imag");
    }
}

int main(void) {
    srand(42);
    test_zlarfp_basic();
    print_test_summary("zlarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}