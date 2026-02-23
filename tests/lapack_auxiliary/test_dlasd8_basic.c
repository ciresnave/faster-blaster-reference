/* Test for dlasd8_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr, int *lddifr, double *dsigma, double *work, int *info);

static void test_dlasd8_basic(void) {
    TEST_SUITE("dlasd8_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int icompq = 0;
    int k = 0;
    double d[1] = {0.0};
    double z[1] = {0.0};
    double vf[1] = {0.0};
    double vl[1] = {0.0};
    double difl[1] = {0.0};
    double difr[1] = {0.0};
    int lddifr = 0;
    double dsigma[1] = {0.0};
    double work[1] = {0.0};
    int info = 0;
        dlasd8_(&icompq, &k, d, z, vf, vl, difl, difr, &lddifr, dsigma, work, &info);
    ASSERT_TRUE(info == 0, "dlasd8_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasd8_basic();
    print_test_summary("dlasd8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
