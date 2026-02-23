/* Test for dlaeda_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, double *givnum, double *q, int *qptr, double *z, int *zptr, double *work, int *info);

static void test_dlaeda_basic(void) {
    TEST_SUITE("dlaeda_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int tlvls = 0;
    int curlvl = 0;
    int curpbm = 0;
    int prmptr = 0;
    int perm = 0;
    int givptr = 0;
    int givcol = 0;
    double givnum[1] = {0.0};
    double q[1] = {0.0};
    int qptr = 0;
    double z[1] = {0.0};
    int zptr = 0;
    double work[1] = {0.0};
    int info = 0;
        dlaeda_(&n, &tlvls, &curlvl, &curpbm, &prmptr, &perm, &givptr, &givcol, givnum, q, &qptr, z, &zptr, work, &info);
    ASSERT_TRUE(info == 0, "dlaeda_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaeda_basic();
    print_test_summary("dlaeda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
