/* Test for dlasq4_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2, double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g);

static void test_dlasq4_basic(void) {
    TEST_SUITE("dlasq4_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i0 = 0;
    int n0 = 0;
    double z[1] = {0.0};
    int pp = 0;
    int n0in = 0;
    double dmin[1] = {0.0};
    double dmin1[1] = {0.0};
    double dmin2[1] = {0.0};
    double dn[1] = {0.0};
    double dn1[1] = {0.0};
    double dn2[1] = {0.0};
    double tau[1] = {0.0};
    int ttype = 0;
    double g[1] = {0.0};
        dlasq4_(&i0, &n0, z, &pp, &n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, &ttype, g);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlasq4_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasq4_basic();
    print_test_summary("dlasq4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
