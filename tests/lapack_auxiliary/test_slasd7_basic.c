/* Test for slasd7_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, int *dsigma, float *w, float *ww, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, int *info);

static void test_slasd7_basic(void) {
    TEST_SUITE("slasd7_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int icompq = 0;
    int nl = 0;
    int nr = 0;
    int sqre = 0;
    int k = 0;
    float d[1] = {0.0f};
    float z[1] = {0.0f};
    float zw[1] = {0.0f};
    int dsigma = 0;
    float w[1] = {0.0f};
    float ww[1] = {0.0f};
    int perm = 0;
    int givptr = 0;
    int givcol = 0;
    int ldgcol = 0;
    float givnum[1] = {0.0f};
    int ldgnum = 0;
    int info = 0;
        slasd7_(&icompq, &nl, &nr, &sqre, &k, d, z, zw, &dsigma, w, ww, &perm, &givptr, &givcol, &ldgcol, givnum, &ldgnum, &info);
    ASSERT_TRUE(info == 0, "slasd7_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasd7_basic();
    print_test_summary("slasd7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
