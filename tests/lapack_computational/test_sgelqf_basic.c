/* Test for sgelqf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgelqf_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *lwork, int *info);

static void test_sgelqf_basic(void) {
    TEST_SUITE("sgelqf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        sgelqf_(&m, &n, A, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "sgelqf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgelqf_basic();
    print_test_summary("sgelqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
