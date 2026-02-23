/* Test for dlasd7_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, int *dsigma, double *w, double *ww, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, int *info);

static void test_dlasd7_basic(void) {
    TEST_SUITE("dlasd7_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int icompq = 0;
    int nl = 0;
    int nr = 0;
    int sqre = 0;
    int k = 0;
    double d[1] = {0.0};
    double z[1] = {0.0};
    double zw[1] = {0.0};
    int dsigma = 0;
    double w[1] = {0.0};
    double ww[1] = {0.0};
    int perm = 0;
    int givptr = 0;
    int givcol = 0;
    int ldgcol = 0;
    double givnum[1] = {0.0};
    int ldgnum = 0;
    int info = 0;
        dlasd7_(&icompq, &nl, &nr, &sqre, &k, d, z, zw, &dsigma, w, ww, &perm, &givptr, &givcol, &ldgcol, givnum, &ldgnum, &info);
    ASSERT_TRUE(info == 0, "dlasd7_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlasd7_basic();
    print_test_summary("dlasd7_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
