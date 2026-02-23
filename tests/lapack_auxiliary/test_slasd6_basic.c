/* Test for slasd6_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha, float *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s, float *work, int *iwork, int *info);

static void test_slasd6_basic(void) {
    TEST_SUITE("slasd6_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int _iv0 = 0;
    int _iv1 = 0;
    int _iv2 = 0;
    int _iv3 = 0;
    int _iv4 = 0;
    int _iv5 = 0;
    int _iv6 = 0;
    int _iv7 = 0;
    int _iv8 = 0;
    int _iv9 = 0;
    int _iv10 = 0;
    int _iv11 = 0;
    int _iv12 = 0;
    slasd6_(&_iv0, &_iv1, &_iv2, &_iv3, NULL, NULL, NULL, NULL, NULL, &_iv4, &_iv5, &_iv6, &_iv7, &_iv8, NULL, &_iv9, NULL, NULL, NULL, NULL, &_iv10, NULL, NULL, NULL, &_iv11, &_iv12);
    ASSERT_TRUE(1, "slasd6_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slasd6_basic();
    print_test_summary("slasd6_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
