/* Test for sorgql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sorgql_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work, const int *lwork, int *info);

static void test_sorgql_basic(void) {
    TEST_SUITE("sorgql_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int k = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sorgql_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sorgql_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sorgql_basic();
    print_test_summary("sorgql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
