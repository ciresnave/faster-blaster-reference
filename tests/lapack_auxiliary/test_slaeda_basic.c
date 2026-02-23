/* Test for slaeda_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *q, int *qptr, float *z, int *zptr, float *work, int *info);

static void test_slaeda_basic(void) {
    TEST_SUITE("slaeda_ basic");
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
    float givnum[1] = {0.0f};
    float q[1] = {0.0f};
    int qptr = 0;
    float z[1] = {0.0f};
    int zptr = 0;
    float work[1] = {0.0f};
    int info = 0;
        slaeda_(&n, &tlvls, &curlvl, &curpbm, &prmptr, &perm, &givptr, &givcol, givnum, q, &qptr, z, &zptr, work, &info);
    ASSERT_TRUE(info == 0, "slaeda_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaeda_basic();
    print_test_summary("slaeda_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
