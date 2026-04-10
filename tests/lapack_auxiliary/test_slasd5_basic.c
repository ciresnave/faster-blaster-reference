/* Focused tests for slasd5_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);

static void test_slasd5_basic(void) {
    TEST_SUITE("slasd5_ basic");

    TEST_CASE("Uses the selected diagonal value when RHO is zero");
    {
        int i = 1;
        float d[2] = {3.0F, 5.0F};
        float z[2] = {4.0F, 12.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 0.0F;
        float dsigma = -1.0F;
        float work[2] = {0.0F, 0.0F};

        slasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_FLT(dsigma, 3.0F, 0.0F, "slasd5 sigma with zero rho");
        ASSERT_EQ_FLT(delta[0], 0.0F, 0.0F, "slasd5 delta0 with zero rho");
        ASSERT_EQ_FLT(delta[1], 2.0F, 1.0e-6F, "slasd5 delta1 with zero rho");
        ASSERT_EQ_FLT(work[0], 6.0F, 1.0e-6F, "slasd5 work0 with zero rho");
        ASSERT_EQ_FLT(work[1], 8.0F, 1.0e-6F, "slasd5 work1 with zero rho");
    }

    TEST_CASE("Uses the first secular component when I is one");
    {
        int i = 1;
        float d[2] = {3.0F, 5.0F};
        float z[2] = {4.0F, 12.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 1.0F;
        float dsigma = -1.0F;
        float work[2] = {0.0F, 0.0F};

        slasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_FLT(dsigma, 5.0F, 1.0e-6F, "slasd5 sigma for first root");
        ASSERT_EQ_FLT(delta[0], -2.0F, 1.0e-6F, "slasd5 delta0 for first root");
        ASSERT_EQ_FLT(delta[1], 0.0F, 1.0e-6F, "slasd5 delta1 for first root");
        ASSERT_EQ_FLT(work[0], 8.0F, 1.0e-6F, "slasd5 work0 for first root");
        ASSERT_EQ_FLT(work[1], 10.0F, 1.0e-6F, "slasd5 work1 for first root");
    }

    TEST_CASE("Uses the second secular component when I is two");
    {
        int i = 2;
        float d[2] = {3.0F, 5.0F};
        float z[2] = {4.0F, 12.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 1.0F;
        float dsigma = -1.0F;
        float work[2] = {0.0F, 0.0F};

        slasd5_(&i, d, z, delta, &rho, &dsigma, work);

        ASSERT_EQ_FLT(dsigma, 13.0F, 1.0e-6F, "slasd5 sigma for second root");
        ASSERT_EQ_FLT(delta[0], -10.0F, 1.0e-6F, "slasd5 delta0 for second root");
        ASSERT_EQ_FLT(delta[1], -8.0F, 1.0e-6F, "slasd5 delta1 for second root");
        ASSERT_EQ_FLT(work[0], 16.0F, 1.0e-6F, "slasd5 work0 for second root");
        ASSERT_EQ_FLT(work[1], 18.0F, 1.0e-6F, "slasd5 work1 for second root");
    }
}

int main(void) {
    srand(42);
    test_slasd5_basic();
    print_test_summary("slasd5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
