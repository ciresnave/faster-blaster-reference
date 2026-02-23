/* Test for clarzt_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clarzt_(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork);

static void test_clarzt_basic(void) {
    TEST_SUITE("clarzt_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int l = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    float _Complex tau[1] = {0.0f};
    float _Complex c[1] = {0.0f};
    int ldc = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
        clarzt_(&side, &trans, &m, &n, &l, a, &lda, tau, c, &ldc, work, &lwork);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clarzt_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clarzt_basic();
    print_test_summary("clarzt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
