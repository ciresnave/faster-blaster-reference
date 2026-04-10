/* Focused tests for dlasq4_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2,
                    double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g);

static void test_dlasq4_basic(void) {
    TEST_SUITE("dlasq4_ basic");

    TEST_CASE("Returns default shift state for invalid bounds");
    {
        int i0 = 4;
        int n0 = 1;
        double z[1] = {1.0};
        int pp = 1;
        int n0in = 1;
        double dmin = 2.0;
        double dmin1 = 3.0;
        double dmin2 = 4.0;
        double dn = 5.0;
        double dn1 = 6.0;
        double dn2 = 7.0;
        double tau = 9.0;
        int ttype = 99;
        double g = 8.0;

        dlasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_DBL(tau, 0.0, 0.0, "dlasq4 invalid tau");
        ASSERT_EQ_INT(ttype, -1, "dlasq4 invalid ttype");
        ASSERT_EQ_DBL(g, 0.0, 0.0, "dlasq4 invalid g");
    }

    TEST_CASE("Chooses a shift from the minimum secular estimate");
    {
        int i0 = 1;
        int n0 = 4;
        double z[1] = {-2.75};
        int pp = 0;
        int n0in = 4;
        double dmin = 5.0;
        double dmin1 = 4.0;
        double dmin2 = 3.0;
        double dn = 2.0;
        double dn1 = 1.0;
        double dn2 = 6.0;
        double tau = 0.0;
        int ttype = 0;
        double g = 0.0;

        dlasq4_(&i0, &n0, z, &pp, &n0in, &dmin, &dmin1, &dmin2, &dn, &dn1, &dn2, &tau, &ttype, &g);

        ASSERT_EQ_DBL(tau, 0.5, 0.0, "dlasq4 tau");
        ASSERT_EQ_INT(ttype, 1, "dlasq4 ttype");
        ASSERT_EQ_DBL(g, 2.75, 0.0, "dlasq4 g");
    }
}

int main(void) {
    srand(42);
    test_dlasq4_basic();
    print_test_summary("dlasq4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
