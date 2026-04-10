/* Tests for zlarfg_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau);

static void test_zlarfg_basic(void) {
    TEST_SUITE("zlarfg_ basic");

    TEST_CASE("Trivial n=1 leaves alpha unchanged");
    {
        int n = 1;
        int incx = 1;
        double _Complex alpha = 2.0 + (3.0 * _Complex_I);
        double _Complex x[1] = {7.0 + (1.0 * _Complex_I)};
        double _Complex tau = -1.0 + (0.5 * _Complex_I);

        zlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), 2.0, 1.0e-12, "zlarfg trivial alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 3.0, 1.0e-12, "zlarfg trivial alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 7.0, 1.0e-12, "zlarfg trivial x real");
        ASSERT_EQ_DBL(cimag(x[0]), 1.0, 1.0e-12, "zlarfg trivial x imag");
        ASSERT_EQ_DBL(creal(tau), 0.0, 1.0e-12, "zlarfg trivial tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfg trivial tau imag");
    }

    TEST_CASE("Basic real-valued input matches reference values");
    {
        int n = 2;
        int incx = 1;
        double _Complex alpha = 1.0 + (0.0 * _Complex_I);
        double _Complex x[1] = {1.0 + (0.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), -1.4142135623730951, 1.0e-12, "zlarfg basic alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfg basic alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 0.4142135623730951, 1.0e-12, "zlarfg basic x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfg basic x imag");
        ASSERT_EQ_DBL(creal(tau), 1.7071067811865475, 1.0e-12, "zlarfg basic tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfg basic tau imag");
    }

    TEST_CASE("Complex alpha with zero tail becomes real beta");
    {
        int n = 2;
        int incx = 1;
        double _Complex alpha = 1.0 + (1.0 * _Complex_I);
        double _Complex x[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), -1.4142135623730951, 1.0e-12, "zlarfg complex alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfg complex alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 0.0, 1.0e-12, "zlarfg complex alpha x real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfg complex alpha x imag");
        ASSERT_EQ_DBL(creal(tau), 1.7071067811865475, 1.0e-12, "zlarfg complex alpha tau real");
        ASSERT_EQ_DBL(cimag(tau), -0.7071067811865475, 1.0e-12, "zlarfg complex alpha tau imag");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        double _Complex alpha = 2.0 + (0.0 * _Complex_I);
        double _Complex x[4] = {1.0 + (0.0 * _Complex_I), 9.0 + (1.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),
                                8.0 + (2.0 * _Complex_I)};
        double _Complex tau = 0.0 + (0.0 * _Complex_I);

        zlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(creal(alpha), -3.0, 1.0e-12, "zlarfg stride alpha real");
        ASSERT_EQ_DBL(cimag(alpha), 0.0, 1.0e-12, "zlarfg stride alpha imag");
        ASSERT_EQ_DBL(creal(x[0]), 0.2, 1.0e-12, "zlarfg stride x0 real");
        ASSERT_EQ_DBL(cimag(x[0]), 0.0, 1.0e-12, "zlarfg stride x0 imag");
        ASSERT_EQ_DBL(creal(x[2]), 0.4, 1.0e-12, "zlarfg stride x2 real");
        ASSERT_EQ_DBL(cimag(x[2]), 0.0, 1.0e-12, "zlarfg stride x2 imag");
        ASSERT_EQ_DBL(creal(x[1]), 9.0, 1.0e-12, "zlarfg stride unused x1 real");
        ASSERT_EQ_DBL(cimag(x[1]), 1.0, 1.0e-12, "zlarfg stride unused x1 imag");
        ASSERT_EQ_DBL(creal(x[3]), 8.0, 1.0e-12, "zlarfg stride unused x3 real");
        ASSERT_EQ_DBL(cimag(x[3]), 2.0, 1.0e-12, "zlarfg stride unused x3 imag");
        ASSERT_EQ_DBL(creal(tau), 1.6666666666666667, 1.0e-12, "zlarfg stride tau real");
        ASSERT_EQ_DBL(cimag(tau), 0.0, 1.0e-12, "zlarfg stride tau imag");
    }
}

int main(void) {
    srand(42);
    test_zlarfg_basic();
    print_test_summary("zlarfg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
