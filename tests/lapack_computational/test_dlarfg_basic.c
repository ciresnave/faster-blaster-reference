/* Tests for dlarfg_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarfg_(int *n, double *alpha, double *x, int *incx, double *tau);

static void test_dlarfg_basic(void) {
    TEST_SUITE("dlarfg_ basic");

    TEST_CASE("Trivial n=1 leaves alpha unchanged");
    {
        int n = 1;
        int incx = 1;
        double alpha = 2.5;
        double x[1] = {7.0};
        double tau = -1.0;

        dlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 2.5, 1.0e-12, "dlarfg trivial alpha");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-12, "dlarfg trivial x");
        ASSERT_EQ_DBL(tau, 0.0, 1.0e-12, "dlarfg trivial tau");
    }

    TEST_CASE("Zero tail returns tau zero");
    {
        int n = 3;
        int incx = 1;
        double alpha = -4.0;
        double x[2] = {0.0, 0.0};
        double tau = 3.0;

        dlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, -4.0, 1.0e-12, "dlarfg zero tail alpha");
        ASSERT_EQ_DBL(x[0], 0.0, 1.0e-12, "dlarfg zero tail x0");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0e-12, "dlarfg zero tail x1");
        ASSERT_EQ_DBL(tau, 0.0, 1.0e-12, "dlarfg zero tail tau");
    }

    TEST_CASE("Basic two-element reflector matches reference values");
    {
        int n = 2;
        int incx = 1;
        double alpha = 1.0;
        double x[1] = {1.0};
        double tau = 0.0;

        dlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, -1.4142135623730951, 1.0e-12, "dlarfg basic alpha");
        ASSERT_EQ_DBL(x[0], 0.4142135623730951, 1.0e-12, "dlarfg basic x");
        ASSERT_EQ_DBL(tau, 1.7071067811865475, 1.0e-12, "dlarfg basic tau");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        double alpha = 2.0;
        double x[4] = {1.0, 99.0, 2.0, 88.0};
        double tau = 0.0;

        dlarfg_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, -3.0, 1.0e-12, "dlarfg stride alpha");
        ASSERT_EQ_DBL(x[0], 0.2, 1.0e-12, "dlarfg stride x0");
        ASSERT_EQ_DBL(x[2], 0.4, 1.0e-12, "dlarfg stride x2");
        ASSERT_EQ_DBL(x[1], 99.0, 1.0e-12, "dlarfg stride unused x1");
        ASSERT_EQ_DBL(x[3], 88.0, 1.0e-12, "dlarfg stride unused x3");
        ASSERT_EQ_DBL(tau, 1.6666666666666667, 1.0e-12, "dlarfg stride tau");
    }
}

int main(void) {
    srand(42);
    test_dlarfg_basic();
    print_test_summary("dlarfg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
