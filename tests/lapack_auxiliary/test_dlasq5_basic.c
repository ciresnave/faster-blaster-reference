/* Focused tests for dlasq5_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
                    double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);

static void test_dlasq5_basic(void) {
    TEST_SUITE("dlasq5_ basic");

    TEST_CASE("Clears minima for invalid bounds");
    {
        int i0 = 4;
        int n0 = 3;
        double z[1] = {1.0};
        int pp = 0;
        double tau = 0.5;
        double sigma = 1.25;
        double dmin = 9.0;
        double dmin1 = 8.0;
        double dmin2 = 7.0;
        double dn = 6.0;
        double dnm1 = 5.0;
        double dnm2 = 4.0;
        int ieee = 1;

        dlasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_DBL(dmin, 0.0, 0.0, "dlasq5 invalid dmin");
        ASSERT_EQ_DBL(dn, 0.0, 0.0, "dlasq5 invalid dn");
        ASSERT_EQ_DBL(sigma, 1.25, 0.0, "dlasq5 invalid sigma unchanged");
    }

    TEST_CASE("Advances the dqds state for active input");
    {
        int i0 = 1;
        int n0 = 4;
        double z[4] = {-5.0, 4.0, -2.0, 1.0};
        int pp = 0;
        double tau = 0.5;
        double sigma = 0.25;
        double dmin = 0.0;
        double dmin1 = 0.0;
        double dmin2 = 0.0;
        double dn = 0.0;
        double dnm1 = 0.0;
        double dnm2 = 0.0;
        int ieee = 1;

        dlasq5_(&i0, &n0, z, &pp, &tau, &sigma, &dmin, &dmin1, &dmin2, &dn, &dnm1, &dnm2, &ieee);

        ASSERT_EQ_DBL(sigma, 0.75, 0.0, "dlasq5 sigma");
        ASSERT_EQ_DBL(dmin, 0.5, 0.0, "dlasq5 dmin");
        ASSERT_EQ_DBL(dmin1, 1.5, 0.0, "dlasq5 dmin1");
        ASSERT_EQ_DBL(dmin2, 3.5, 0.0, "dlasq5 dmin2");
        ASSERT_EQ_DBL(dn, 0.5, 0.0, "dlasq5 dn");
        ASSERT_EQ_DBL(z[0], 4.5, 0.0, "dlasq5 z0");
    }
}

int main(void) {
    srand(42);
    test_dlasq5_basic();
    print_test_summary("dlasq5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
