/* Test for dlasq3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dlasq3_(int *i0, int *n0, double *z, int *pp,
    double *dmin, double *sigma, double *desig, double *qmax,
    int *nfail, int *iter, int *ndiv, int *ieee,
    int *ttype, double *dmin1, double *dmin2,
    double *dn, double *dn1, double *dn2, double *g, double *tau);

static void test_dlasq3_basic(void) {
    TEST_SUITE("dlasq3_ basic");
    TEST_CASE("QR iteration increments iter (fails if stub)");
    {
        int i0 = 1, n0 = 2, pp = 0, nfail = 0, iter = 0, ndiv = 0, ieee = 1, ttype = 0;
        double z[8] = {4.0, 0.0, 4.0, 0.0, 4.0, 0.0, 4.0, 0.0};
        double dmin = 0.0, sigma = 0.0, desig = 0.0, qmax = 4.0;
        double dmin1 = 0.0, dmin2 = 0.0, dn = 4.0, dn1 = 4.0, dn2 = 4.0, g = 0.0, tau = 0.0;
        dlasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax,
                &nfail, &iter, &ndiv, &ieee, &ttype,
                &dmin1, &dmin2, &dn, &dn1, &dn2, &g, &tau);
        ASSERT_TRUE(iter > 0, "dlasq3_ performs QR iteration (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_dlasq3_basic();
    print_test_summary("dlasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
