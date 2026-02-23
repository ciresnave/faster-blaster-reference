/* Test for slasd8_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr, int *lddifr, float *dsigma, float *work, int *info);

static void test_slasd8_basic(void) {
    TEST_SUITE("slasd8_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int icompq = 0;
    int k = 0;
    float d[1] = {0.0f};
    float z[1] = {0.0f};
    float vf[1] = {0.0f};
    float vl[1] = {0.0f};
    float difl[1] = {0.0f};
    float difr[1] = {0.0f};
    int lddifr = 0;
    float dsigma[1] = {0.0f};
    float work[1] = {0.0f};
    int info = 0;
        slasd8_(&icompq, &k, d, z, vf, vl, difl, difr, &lddifr, dsigma, work, &info);
    ASSERT_TRUE(info == 0, "slasd8_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasd8_basic();
    print_test_summary("slasd8_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
