/* Focused tests for slasq3_ */
#include "../test_common.h"

#include <stdlib.h>

extern void slasq3_(int *i0, int *n0, float *z, int *pp,
    float *dmin, float *sigma, float *desig, float *qmax,
    int *nfail, int *iter, int *ndiv, int *ieee,
    int *ttype, float *dmin1, float *dmin2,
    float *dn, float *dn1, float *dn2, float *g, float *tau);

static void test_slasq3_basic(void) {
    TEST_SUITE("slasq3_ basic");

    TEST_CASE("Counts a failure when N0 is before I0");
    {
        int i0 = 3;
        int n0 = 2;
        int pp = 0;
        int nfail = 0;
        int iter = 0;
        int ndiv = 0;
        int ieee = 1;
        int ttype = 0;
        float z[2] = {1.0F, 0.0F};
        float dmin = 0.0F;
        float sigma = 0.0F;
        float desig = 0.0F;
        float qmax = 0.0F;
        float dmin1 = 0.0F;
        float dmin2 = 0.0F;
        float dn = 0.0F;
        float dn1 = 0.0F;
        float dn2 = 0.0F;
        float g = 0.0F;
        float tau = 0.25F;

        slasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(nfail, 1, "slasq3 nfail");
        ASSERT_EQ_INT(iter, 0, "slasq3 iter unchanged on failure");
    }

    TEST_CASE("Advances the iteration state for active input");
    {
        int i0 = 1;
        int n0 = 3;
        int pp = 0;
        int nfail = 0;
        int iter = 0;
        int ndiv = 0;
        int ieee = 1;
        int ttype = 0;
        float z[4] = {5.0F, 0.0F, 4.0F, 0.0F};
        float dmin = 0.0F;
        float sigma = 1.0F;
        float desig = 0.0F;
        float qmax = 4.0F;
        float dmin1 = 0.0F;
        float dmin2 = 0.0F;
        float dn = 2.5F;
        float dn1 = 3.5F;
        float dn2 = 4.5F;
        float g = 0.0F;
        float tau = 0.25F;

        slasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(iter, 1, "slasq3 iter");
        ASSERT_EQ_INT(ndiv, 3, "slasq3 ndiv");
        ASSERT_EQ_FLT(sigma, 1.25F, 0.0F, "slasq3 sigma");
        ASSERT_EQ_FLT(desig, 1.25F, 0.0F, "slasq3 desig");
        ASSERT_EQ_FLT(dmin, 2.5F, 0.0F, "slasq3 dmin");
        ASSERT_EQ_FLT(qmax, 5.0F, 0.0F, "slasq3 qmax");
    }
}

int main(void) {
    srand(42);
    test_slasq3_basic();
    print_test_summary("slasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
