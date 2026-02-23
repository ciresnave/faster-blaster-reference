/* Test for zlarfx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work);

static void test_zlarfx_basic(void) {
    TEST_SUITE("zlarfx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    double _Complex v[1] = {0.0};
    int incv = 0;
    double _Complex tau[1] = {0.0};
    double _Complex c[1] = {0.0};
    int ldc = 1;
    double _Complex work[1] = {0.0};
        zlarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlarfx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlarfx_basic();
    print_test_summary("zlarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
