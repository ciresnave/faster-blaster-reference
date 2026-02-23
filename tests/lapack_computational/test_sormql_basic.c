/* Test for sormql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *A, const int *lda, const float *tau, float *C, const int *ldc, float *work, const int *lwork, int *info);

static void test_sormql_basic(void) {
    TEST_SUITE("sormql_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char side = 'N';
    char trans = 'N';
    int m = 0;
    int n = 0;
    int k = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float C[1] = {0.0f};
    int ldc = 1;
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sormql_(&side, &trans, &m, &n, &k, A, &lda, tau, C, &ldc, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sormql_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sormql_basic();
    print_test_summary("sormql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
