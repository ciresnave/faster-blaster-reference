/* Test for slasq5_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1, float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee);

static void test_slasq5_basic(void) {
    TEST_SUITE("slasq5_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i0 = 0;
    int n0 = 0;
    float z[1] = {0.0f};
    int pp = 0;
    float tau[1] = {0.0f};
    float sigma[1] = {0.0f};
    float dmin[1] = {0.0f};
    float dmin1[1] = {0.0f};
    float dmin2[1] = {0.0f};
    float dn[1] = {0.0f};
    float dnm1[1] = {0.0f};
    float dnm2[1] = {0.0f};
    int ieee = 0;
        slasq5_(&i0, &n0, z, &pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, &ieee);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slasq5_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasq5_basic();
    print_test_summary("slasq5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
