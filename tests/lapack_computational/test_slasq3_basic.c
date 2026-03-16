/* Test for slasq3_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void slasq3_(int *i0, int *n0, float *z, int *pp,
    float *dmin, float *sigma, float *desig, float *qmax,
    int *nfail, int *iter, int *ndiv, int *ieee,
    int *ttype, float *dmin1, float *dmin2,
    float *dn, float *dn1, float *dn2, float *g, float *tau);

static void test_slasq3_basic(void) {
    TEST_SUITE("slasq3_ basic");
    TEST_CASE("QR iteration increments iter (fails if stub)");
    {
        int i0 = 1, n0 = 2, pp = 0, nfail = 0, iter = 0, ndiv = 0, ieee = 1, ttype = 0;
        float z[8] = {4.0f, 0.0f, 4.0f, 0.0f, 4.0f, 0.0f, 4.0f, 0.0f};
        float dmin = 0.0f, sigma = 0.0f, desig = 0.0f, qmax = 4.0f;
        float dmin1 = 0.0f, dmin2 = 0.0f, dn = 4.0f, dn1 = 4.0f, dn2 = 4.0f, g = 0.0f, tau = 0.0f;
        slasq3_(&i0, &n0, z, &pp, &dmin, &sigma, &desig, &qmax,
                &nfail, &iter, &ndiv, &ieee, &ttype,
                &dmin1, &dmin2, &dn, &dn1, &dn2, &g, &tau);
        ASSERT_TRUE(iter > 0, "slasq3_ performs QR iteration (fails if stub)");
    }
}

int main(void) {
    srand(42);
    test_slasq3_basic();
    print_test_summary("slasq3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
