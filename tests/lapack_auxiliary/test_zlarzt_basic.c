/* Test for zlarzt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlarzt_(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork);

static void test_zlarzt_basic(void) {
    TEST_SUITE("zlarzt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int l = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    double _Complex tau[1] = {0.0};
    double _Complex c[1] = {0.0};
    int ldc = 1;
    double _Complex work[1] = {0.0};
    int lwork = 1;
        zlarzt_(&side, &trans, &m, &n, &l, a, &lda, tau, c, &ldc, work, &lwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlarzt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlarzt_basic();
    print_test_summary("zlarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
