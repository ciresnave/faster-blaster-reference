/* Focused tests for slasq5_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1,
                    float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee);

static void test_slasq5_basic(void) {
    TEST_SUITE("slasq5_ basic");

    TEST_CASE("Clears minima for invalid bounds");
    {
        int i0 = 3;
        int n0 = 2;
        float z[1] = {1.0F};
        int pp = 0;
        float tau = 0.5F;
        float sigma = 1.25F;
        float dmin = 9.0F;
        float dmin1 = 8.0F;
        float dmin2 = 7.0F;
        float dn = 6.0F;
        float dnm1 = 5.0F;
        float dnm2 = 4.0F;
        int ieee = 1;

        slasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_FLT(dmin, 0.0F, 0.0F, "slasq5 invalid dmin");
        ASSERT_EQ_FLT(dn, 0.0F, 0.0F, "slasq5 invalid dn");
        ASSERT_EQ_FLT(sigma, 1.25F, 0.0F, "slasq5 invalid sigma unchanged");
    }

    TEST_CASE("Advances the dqds state for active input");
    {
        int i0 = 1;
        int n0 = 3;
        float z[3] = {-4.0F, 3.0F, -2.0F};
        int pp = 0;
        float tau = 1.0F;
        float sigma = 0.5F;
        float dmin = 0.0F;
        float dmin1 = 0.0F;
        float dmin2 = 0.0F;
        float dn = 0.0F;
        float dnm1 = 0.0F;
        float dnm2 = 0.0F;
        int ieee = 1;

        slasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_FLT(sigma, 1.5F, 0.0F, "slasq5 sigma");
        ASSERT_EQ_FLT(dmin, 1.0F, 0.0F, "slasq5 dmin");
        ASSERT_EQ_FLT(dmin1, 2.0F, 0.0F, "slasq5 dmin1");
        ASSERT_EQ_FLT(dmin2, 3.0F, 0.0F, "slasq5 dmin2");
        ASSERT_EQ_FLT(dn, 1.0F, 0.0F, "slasq5 dn");
        ASSERT_EQ_FLT(z[0], 3.0F, 0.0F, "slasq5 z0");
    }
}

int main(void) {
    srand(42);
    test_slasq5_basic();
    print_test_summary("slasq5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
