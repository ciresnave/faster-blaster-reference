/* Test for dlarzb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *v, int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);

static void test_dlarzb_basic(void) {
    TEST_SUITE("dlarzb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    char direct = 'N';
    char storev = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    double v[1] = {0.0};
    int ldv = 1;
    double t[1] = {0.0};
    int ldt = 0;
    double c[1] = {0.0};
    int ldc = 1;
    double work[1] = {0.0};
    int ldwork = 0;
        dlarzb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlarzb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlarzb_basic();
    print_test_summary("dlarzb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
