/* Focused tests for slaed5_ */
#include "../test_common.h"

#include <math.h>
#include <stdlib.h>

extern void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam);

static void test_slaed5_basic(void) {
    TEST_SUITE("slaed5_ basic");

    TEST_CASE("Rejects an out-of-range eigenvalue index safely");
    {
        int i = 0;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {0.0F, 1.0F};
        float delta[2] = {9.0F, 9.0F};
        float rho = 2.0F;
        float dlam = 7.0F;

        slaed5_(&i, d, z, delta, &rho, &dlam);

        ASSERT_EQ_FLT(dlam, 0.0F, 1.0e-6F, "slaed5 invalid index root");
        ASSERT_EQ_FLT(delta[0], 0.0F, 1.0e-6F, "slaed5 invalid index first delta");
        ASSERT_EQ_FLT(delta[1], 0.0F, 1.0e-6F, "slaed5 invalid index second delta");
    }

    TEST_CASE("Computes both 2x2 secular roots and normalized delta vectors");
    {
        const float root_half = 0.7071067811865475244F;
        int i1 = 1;
        int i2 = 2;
        float d[2] = {1.0F, 4.0F};
        float z[2] = {root_half, root_half};
        float delta1[2] = {0.0F, 0.0F};
        float delta2[2] = {0.0F, 0.0F};
        float rho = 2.0F;
        float dlam1 = 0.0F;
        float dlam2 = 0.0F;
        float dot = 0.0F;
        float norm1 = 0.0F;
        float norm2 = 0.0F;

        slaed5_(&i1, d, z, delta1, &rho, &dlam1);
        slaed5_(&i2, d, z, delta2, &rho, &dlam2);

        norm1 = sqrtf((delta1[0] * delta1[0]) + (delta1[1] * delta1[1]));
        norm2 = sqrtf((delta2[0] * delta2[0]) + (delta2[1] * delta2[1]));
        dot = (delta1[0] * delta2[0]) + (delta1[1] * delta2[1]);

        ASSERT_EQ_FLT(dlam1, 0.5F * (7.0F - sqrtf(13.0F)), 1.0e-5F, "slaed5 first root");
        ASSERT_EQ_FLT(dlam2, 0.5F * (7.0F + sqrtf(13.0F)), 1.0e-5F, "slaed5 second root");
        ASSERT_EQ_FLT(norm1, 1.0F, 1.0e-5F, "slaed5 first delta norm");
        ASSERT_EQ_FLT(norm2, 1.0F, 1.0e-5F, "slaed5 second delta norm");
        ASSERT_EQ_FLT(dot, 0.0F, 1.0e-5F, "slaed5 delta vectors orthogonal");
    }
}

int main(void) {
    srand(42);
    test_slaed5_basic();
    print_test_summary("slaed5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
