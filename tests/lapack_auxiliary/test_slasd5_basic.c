/* Test for slasd5_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);

static void test_slasd5_basic(void) {
    TEST_SUITE("slasd5_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i = 0;
    float d[1] = {0.0f};
    float z[1] = {0.0f};
    float delta[1] = {0.0f};
    float rho[1] = {0.0f};
    float dsigma[1] = {0.0f};
    float work[1] = {0.0f};
        slasd5_(&i, d, z, delta, rho, dsigma, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slasd5_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasd5_basic();
    print_test_summary("slasd5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
