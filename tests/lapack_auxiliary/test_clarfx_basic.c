/* Test for clarfx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work);

static void test_clarfx_basic(void) {
    TEST_SUITE("clarfx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    float _Complex v[1] = {0.0f};
    int incv = 0;
    float _Complex tau[1] = {0.0f};
    float _Complex c[1] = {0.0f};
    int ldc = 1;
    float _Complex work[1] = {0.0f};
        clarfx_(&side, &trans, &m, &n, &k, v, &incv, tau, c, &ldc, work);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clarfx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clarfx_basic();
    print_test_summary("clarfx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
