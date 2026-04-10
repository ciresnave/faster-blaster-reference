/* Focused tests for slasd4_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasd4_(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);

static void test_slasd4_basic(void) {
    TEST_SUITE("slasd4_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        float d[1] = {5.0F};
        float z[1] = {0.0F};
        float delta[1] = {7.0F};
        float rho = 1.0F;
        float sigma = -1.0F;
        float work[1] = {0.0F};
        int info = 0;

        slasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, -1, "slasd4 invalid n");
    }

    TEST_CASE("Rejects negative RHO");
    {
        int n = 1;
        float d[1] = {5.0F};
        float z[1] = {0.0F};
        float delta[1] = {7.0F};
        float rho = -1.0F;
        float sigma = -1.0F;
        float work[1] = {0.0F};
        int info = 0;

        slasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, -5, "slasd4 invalid rho");
    }

    TEST_CASE("Quick-returns for zero-sized input");
    {
        int n = 0;
        float d[1] = {5.0F};
        float z[1] = {0.0F};
        float delta[1] = {7.0F};
        float rho = 1.0F;
        float sigma = -1.0F;
        float work[1] = {0.0F};
        int info = -1;

        slasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, 0, "slasd4 zero-size info");
        ASSERT_EQ_FLT(sigma, 0.0F, 0.0F, "slasd4 zero-size sigma");
        ASSERT_EQ_FLT(delta[0], 7.0F, 0.0F, "slasd4 leaves delta untouched for zero size");
    }

    TEST_CASE("Uses the first diagonal value as the secular estimate");
    {
        int n = 3;
        float d[3] = {5.0F, 7.5F, 9.0F};
        float z[3] = {1.0F, 2.0F, 3.0F};
        float delta[3] = {0.0F, 0.0F, 0.0F};
        float rho = 2.0F;
        float sigma = -1.0F;
        float work[3] = {0.0F, 0.0F, 0.0F};
        int info = 0;

        slasd4_(&n, d, z, delta, &rho, &sigma, work, &info);

        ASSERT_EQ_INT(info, 0, "slasd4 active info");
        ASSERT_EQ_FLT(sigma, 5.0F, 0.0F, "slasd4 sigma");
        ASSERT_EQ_FLT(delta[0], 0.0F, 0.0F, "slasd4 delta0");
        ASSERT_EQ_FLT(delta[1], 2.5F, 1.0e-6F, "slasd4 delta1");
        ASSERT_EQ_FLT(delta[2], 4.0F, 1.0e-6F, "slasd4 delta2");
    }
}

int main(void) {
    srand(42);
    test_slasd4_basic();
    print_test_summary("slasd4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
