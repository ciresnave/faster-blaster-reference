/* Focused tests for dlasd5_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);

static void test_dlasd5_basic(void) {
    TEST_SUITE("dlasd5_ basic");

    TEST_CASE("Uses the selected diagonal value when RHO is zero");
    {
        int i = 1;
        double d[2] = {3.0, 5.0};
        double z[2] = {4.0, 12.0};
        double delta[2] = {0.0, 0.0};
        double rho = 0.0;
        double dsigma = -1.0;
        double work[2] = {0.0, 0.0};

        dlasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_DBL(dsigma, 3.0, 0.0, "dlasd5 sigma with zero rho");
        ASSERT_EQ_DBL(delta[0], 0.0, 0.0, "dlasd5 delta0 with zero rho");
        ASSERT_EQ_DBL(delta[1], 2.0, 1.0e-12, "dlasd5 delta1 with zero rho");
        ASSERT_EQ_DBL(work[0], 6.0, 1.0e-12, "dlasd5 work0 with zero rho");
        ASSERT_EQ_DBL(work[1], 8.0, 1.0e-12, "dlasd5 work1 with zero rho");
    }

    TEST_CASE("Uses the first secular component when I is one");
    {
        int i = 1;
        double d[2] = {3.0, 5.0};
        double z[2] = {4.0, 12.0};
        double delta[2] = {0.0, 0.0};
        double rho = 1.0;
        double dsigma = -1.0;
        double work[2] = {0.0, 0.0};

        dlasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_DBL(dsigma, 5.0, 1.0e-12, "dlasd5 sigma for first root");
        ASSERT_EQ_DBL(delta[0], -2.0, 1.0e-12, "dlasd5 delta0 for first root");
        ASSERT_EQ_DBL(delta[1], 0.0, 1.0e-12, "dlasd5 delta1 for first root");
        ASSERT_EQ_DBL(work[0], 8.0, 1.0e-12, "dlasd5 work0 for first root");
        ASSERT_EQ_DBL(work[1], 10.0, 1.0e-12, "dlasd5 work1 for first root");
    }

    TEST_CASE("Uses the second secular component when I is two");
    {
        int i = 2;
        double d[2] = {3.0, 5.0};
        double z[2] = {4.0, 12.0};
        double delta[2] = {0.0, 0.0};
        double rho = 1.0;
        double dsigma = -1.0;
        double work[2] = {0.0, 0.0};

        dlasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_DBL(dsigma, 13.0, 1.0e-12, "dlasd5 sigma for second root");
        ASSERT_EQ_DBL(delta[0], -10.0, 1.0e-12, "dlasd5 delta0 for second root");
        ASSERT_EQ_DBL(delta[1], -8.0, 1.0e-12, "dlasd5 delta1 for second root");
        ASSERT_EQ_DBL(work[0], 16.0, 1.0e-12, "dlasd5 work0 for second root");
        ASSERT_EQ_DBL(work[1], 18.0, 1.0e-12, "dlasd5 work1 for second root");
    }
}

int main(void) {
    srand(42);
    test_dlasd5_basic();
    print_test_summary("dlasd5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
