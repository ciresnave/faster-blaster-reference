/* Test for sormqr_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sormqr_(char *side, char *trans, int *m, int *n, int *k, const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);

static void test_sormqr_basic(void) {
    TEST_SUITE("sormqr_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    float a[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float c[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sormqr_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sormqr_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sormqr_basic();
    print_test_summary("sormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
