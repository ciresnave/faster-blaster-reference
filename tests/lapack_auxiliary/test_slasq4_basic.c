/* Focused tests for slasq4_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn,
                    float *dn1, float *dn2, float *tau, int *ttype, float *g);

static void test_slasq4_basic(void) {
    TEST_SUITE("slasq4_ basic");

    TEST_CASE("Returns default shift state for invalid bounds");
    {
        int i0 = 3;
        int n0 = 2;
        float z[1] = {1.0F};
        int pp = 0;
        int n0in = 2;
        float dmin = 2.0F;
        float dmin1 = 3.0F;
        float dmin2 = 4.0F;
        float dn = 5.0F;
        float dn1 = 6.0F;
        float dn2 = 7.0F;
        float tau = 9.0F;
        int ttype = 99;
        float g = 8.0F;

        slasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_FLT(tau, 0.0F, 0.0F, "slasq4 invalid tau");
        ASSERT_EQ_INT(ttype, -1, "slasq4 invalid ttype");
        ASSERT_EQ_FLT(g, 0.0F, 0.0F, "slasq4 invalid g");
    }

    TEST_CASE("Chooses a shift from the minimum secular estimate");
    {
        int i0 = 1;
        int n0 = 3;
        float z[1] = {-3.0F};
        int pp = 1;
        int n0in = 3;
        float dmin = 2.0F;
        float dmin1 = 4.0F;
        float dmin2 = 6.0F;
        float dn = 8.0F;
        float dn1 = 10.0F;
        float dn2 = 12.0F;
        float tau = 0.0F;
        int ttype = 0;
        float g = 0.0F;

        slasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_FLT(tau, 1.0F, 0.0F, "slasq4 tau");
        ASSERT_EQ_INT(ttype, 2, "slasq4 ttype");
        ASSERT_EQ_FLT(g, 3.0F, 0.0F, "slasq4 g");
    }
}

int main(void) {
    srand(42);
    test_slasq4_basic();
    print_test_summary("slasq4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
