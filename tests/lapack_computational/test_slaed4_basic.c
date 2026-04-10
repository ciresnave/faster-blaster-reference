/* Focused tests for slaed4_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *dlam, int *info);

static void test_slaed4_basic(void) {
    TEST_SUITE("slaed4_ basic");

    TEST_CASE("Rejects invalid I");
    {
        int n = 2;
        int i = 3;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {1.0F, 0.0F};
        float delta[2] = {0.0F, 0.0F};
        float rho = 1.0F;
        float dlam = 0.0F;
        int info = 0;

        slaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, -2, "slaed4 invalid i");
    }

    TEST_CASE("Handles the N=1 shortcut");
    {
        int n = 1;
        int i = 1;
        float d[1] = {2.0F};
        float z[1] = {3.0F};
        float delta[1] = {0.0F};
        float rho = 0.5F;
        float dlam = 0.0F;
        int info = 0;

        slaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "slaed4 n=1 info");
        ASSERT_EQ_FLT(dlam, 6.5F, 1.0e-6F, "slaed4 n=1 eigenvalue");
        ASSERT_EQ_FLT(delta[0], 1.0F, 1.0e-6F, "slaed4 n=1 delta");
    }

    TEST_CASE("Finds the first root of a 2x2 rank-one update");
    {
        const float root_half = 0.7071067811865475244F;
        int n = 2;
        int i = 1;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {root_half, root_half};
        float delta[2] = {0.0F, 0.0F};
        float rho = 2.0F;
        float dlam = 0.0F;
        int info = 0;

        slaed4_(&n, &i, d, z, delta, &rho, &dlam, &info);

        ASSERT_EQ_INT(info, 0, "slaed4 2x2 info");
        ASSERT_EQ_FLT(dlam, 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed4 first root");
        ASSERT_EQ_FLT(delta[0], 1.0F - dlam, 1.0e-5F, "slaed4 first delta component");
        ASSERT_EQ_FLT(delta[1], 4.0F - dlam, 1.0e-5F, "slaed4 second delta component");
    }
}

int main(void) {
    srand(42);
    test_slaed4_basic();
    print_test_summary("slaed4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
