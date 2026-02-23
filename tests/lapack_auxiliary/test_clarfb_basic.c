/* Test for clarfb_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work, int *ldwork);

static void test_clarfb_basic(void) {
    TEST_SUITE("clarfb_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    char direct = 'N';
    char storev = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    float _Complex v[1] = {0.0f};
    int ldv = 1;
    float _Complex t[1] = {0.0f};
    int ldt = 0;
    float _Complex c[1] = {0.0f};
    int ldc = 1;
    float _Complex work[1] = {0.0f};
    int ldwork = 0;
        clarfb_(&side, &trans, &direct, &storev, &m, &n, &k, v, &ldv, t, &ldt, c, &ldc, work, &ldwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clarfb_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clarfb_basic();
    print_test_summary("clarfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
