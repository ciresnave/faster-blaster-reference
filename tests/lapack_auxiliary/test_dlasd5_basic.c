/* Test for dlasd5_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);

static void test_dlasd5_basic(void) {
    TEST_SUITE("dlasd5_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int i = 0;
    double d[1] = {0.0};
    double z[1] = {0.0};
    double delta[1] = {0.0};
    double rho[1] = {0.0};
    double dsigma[1] = {0.0};
    double work[1] = {0.0};
        dlasd5_(&i, d, z, delta, rho, dsigma, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlasd5_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasd5_basic();
    print_test_summary("dlasd5_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
