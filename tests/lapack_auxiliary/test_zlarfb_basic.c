/* Test for zlarfb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work, int *ldwork);

static void test_zlarfb_basic(void) {
    TEST_SUITE("zlarfb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    char direct = 'N';
    char storev = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    double _Complex v[1] = {0.0};
    int ldv = 1;
    double _Complex t[1] = {0.0};
    int ldt = 0;
    double _Complex c[1] = {0.0};
    int ldc = 1;
    double _Complex work[1] = {0.0};
    int ldwork = 0;
        zlarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlarfb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlarfb_basic();
    print_test_summary("zlarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
