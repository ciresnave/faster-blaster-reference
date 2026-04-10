/* Tests for dlarfp_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarfp_(int *n, double *alpha, double *x, int *incx, double *tau);

static void test_dlarfp_basic(void) {
    TEST_SUITE("dlarfp_ basic");

    TEST_CASE("n=0 returns tau zero");
    {
        int n = 0;
        int incx = 1;
        double alpha = 3.0;
        double x[1] = {5.0};
        double tau = -1.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 3.0, 1.0e-14, "dlarfp n=0 alpha");
        ASSERT_EQ_DBL(x[0], 5.0, 1.0e-14, "dlarfp n=0 x");
        ASSERT_EQ_DBL(tau, 0.0, 1.0e-14, "dlarfp n=0 tau");
    }

    TEST_CASE("n=1 with positive alpha is identity reflector");
    {
        int n = 1;
        int incx = 1;
        double alpha = 2.5;
        double x[1] = {7.0};
        double tau = -1.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 2.5, 1.0e-14, "dlarfp positive trivial alpha");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-14, "dlarfp positive trivial x");
        ASSERT_EQ_DBL(tau, 0.0, 1.0e-14, "dlarfp positive trivial tau");
    }

    TEST_CASE("n=1 with negative alpha flips sign and tau two");
    {
        int n = 1;
        int incx = 1;
        double alpha = -2.5;
        double x[1] = {7.0};
        double tau = -1.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 2.5, 1.0e-14, "dlarfp negative trivial alpha");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-14, "dlarfp negative trivial x");
        ASSERT_EQ_DBL(tau, 2.0, 1.0e-14, "dlarfp negative trivial tau");
    }

    TEST_CASE("Zero tail with negative alpha clears x and tau two");
    {
        int n = 3;
        int incx = 1;
        double alpha = -4.0;
        double x[2] = {0.0, 0.0};
        double tau = 0.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 4.0, 1.0e-14, "dlarfp zero tail alpha");
        ASSERT_EQ_DBL(x[0], 0.0, 1.0e-14, "dlarfp zero tail x0");
        ASSERT_EQ_DBL(x[1], 0.0, 1.0e-14, "dlarfp zero tail x1");
        ASSERT_EQ_DBL(tau, 2.0, 1.0e-14, "dlarfp zero tail tau");
    }

    TEST_CASE("Basic two-element reflector produces nonnegative beta");
    {
        int n = 2;
        int incx = 1;
        double alpha = 1.0;
        double x[1] = {1.0};
        double tau = 0.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 1.4142135623730951, 1.0e-14, "dlarfp basic alpha");
        ASSERT_EQ_DBL(x[0], -2.4142135623730951, 1.0e-14, "dlarfp basic x");
        ASSERT_EQ_DBL(tau, 0.2928932188134525, 1.0e-14, "dlarfp basic tau");
    }

    TEST_CASE("Strided input updates only used elements");
    {
        int n = 3;
        int incx = 2;
        double alpha = 2.0;
        double x[4] = {1.0, 99.0, 2.0, 88.0};
        double tau = 0.0;

        dlarfp_(&n, &alpha, x, &incx, &tau);

        ASSERT_EQ_DBL(alpha, 3.0, 1.0e-14, "dlarfp stride alpha");
        ASSERT_EQ_DBL(x[0], -1.0, 1.0e-14, "dlarfp stride x0");
        ASSERT_EQ_DBL(x[2], -2.0, 1.0e-14, "dlarfp stride x2");
        ASSERT_EQ_DBL(x[1], 99.0, 1.0e-14, "dlarfp stride unused x1");
        ASSERT_EQ_DBL(x[3], 88.0, 1.0e-14, "dlarfp stride unused x3");
        ASSERT_EQ_DBL(tau, 0.3333333333333333, 1.0e-14, "dlarfp stride tau");
    }
}

int main(void) {
    srand(42);
    test_dlarfp_basic();
    print_test_summary("dlarfp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
