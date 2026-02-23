/* Test for slarzb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, float *v, int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);

static void test_slarzb_basic(void) {
    TEST_SUITE("slarzb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    char direct = 'N';
    char storev = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    int l = 0;
    float v[1] = {0.0f};
    int ldv = 1;
    float t[1] = {0.0f};
    int ldt = 0;
    float c[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
    int ldwork = 0;
        slarzb_(&side, &trans, &direct, &storev, &m, &n, &k, &l, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slarzb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slarzb_basic();
    print_test_summary("slarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
