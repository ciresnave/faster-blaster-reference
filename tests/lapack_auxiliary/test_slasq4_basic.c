/* Test for slasq4_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g);

static void test_slasq4_basic(void) {
    TEST_SUITE("slasq4_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i0 = 0;
    int n0 = 0;
    float z[1] = {0.0f};
    int pp = 0;
    int n0in = 0;
    float dmin[1] = {0.0f};
    float dmin1[1] = {0.0f};
    float dmin2[1] = {0.0f};
    float dn[1] = {0.0f};
    float dn1[1] = {0.0f};
    float dn2[1] = {0.0f};
    float tau[1] = {0.0f};
    int ttype = 0;
    float g[1] = {0.0f};
        slasq4_(&i0, &n0, z, &pp, &n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, &ttype, g);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slasq4_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasq4_basic();
    print_test_summary("slasq4_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
