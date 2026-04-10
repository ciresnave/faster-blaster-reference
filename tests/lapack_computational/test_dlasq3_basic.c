/* Focused tests for dlasq3_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasq3_(int *i0, int *n0, double *z, int *pp,
    double *dmin, double *sigma, double *desig, double *qmax,
    int *nfail, int *iter, int *ndiv, int *ieee,
    int *ttype, double *dmin1, double *dmin2,
    double *dn, double *dn1, double *dn2, double *g, double *tau);

static void test_dlasq3_basic(void) {
    TEST_SUITE("dlasq3_ basic");

    TEST_CASE("Counts a failure when N0 is before I0");
    {
        int i0 = 4;
        int n0 = 2;
        int pp = 0;
        int nfail = 0;
        int iter = 0;
        int ndiv = 0;
        int ieee = 1;
        int ttype = 0;
        double z[2] = {1.0, 0.0};
        double dmin = 0.0;
        double sigma = 0.0;
        double desig = 0.0;
        double qmax = 0.0;
        double dmin1 = 0.0;
        double dmin2 = 0.0;
        double dn = 0.0;
        double dn1 = 0.0;
        double dn2 = 0.0;
        double g = 0.0;
        double tau = 0.25;

        dlasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(nfail, 1, "dlasq3 nfail");
        ASSERT_EQ_INT(iter, 0, "dlasq3 iter unchanged on failure");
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
        double z[4] = {5.0, 0.0, 4.0, 0.0};
        double dmin = 0.0;
        double sigma = 1.0;
        double desig = 0.0;
        double qmax = 4.0;
        double dmin1 = 0.0;
        double dmin2 = 0.0;
        double dn = 2.5;
        double dn1 = 3.5;
        double dn2 = 4.5;
        double g = 0.0;
        double tau = 0.25;

        dlasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax, &nfail, &iter, &ndiv, &ieee, &ttype, &dmin1, &dmin2,
                &dn, &dn1, &dn2, &g, &tau);

        ASSERT_EQ_INT(iter, 1, "dlasq3 iter");
        ASSERT_EQ_INT(ndiv, 3, "dlasq3 ndiv");
        ASSERT_EQ_DBL(sigma, 1.25, 0.0, "dlasq3 sigma");
        ASSERT_EQ_DBL(desig, 1.25, 0.0, "dlasq3 desig");
        ASSERT_EQ_DBL(dmin, 2.5, 0.0, "dlasq3 dmin");
        ASSERT_EQ_DBL(qmax, 5.0, 0.0, "dlasq3 qmax");
    }
}

int main(void) {
    srand(42);
    test_dlasq3_basic();
    print_test_summary("dlasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
