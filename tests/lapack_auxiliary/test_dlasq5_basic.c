/* Test for dlasq5_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1, double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);

static void test_dlasq5_basic(void) {
    TEST_SUITE("dlasq5_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i0 = 0;
    int n0 = 0;
    double z[1] = {0.0};
    int pp = 0;
    double tau[1] = {0.0};
    double sigma[1] = {0.0};
    double dmin[1] = {0.0};
    double dmin1[1] = {0.0};
    double dmin2[1] = {0.0};
    double dn[1] = {0.0};
    double dnm1[1] = {0.0};
    double dnm2[1] = {0.0};
    int ieee = 0;
        dlasq5_(&i0, &n0, z, &pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, &ieee);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlasq5_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasq5_basic();
    print_test_summary("dlasq5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
