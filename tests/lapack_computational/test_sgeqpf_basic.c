/* Test for sgeqpf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgeqpf_(const int *m, const int *n, float *a, const int *lda, int *jpvt, float *tau, float *work, int *info);

static void test_sgeqpf_basic(void) {
    TEST_SUITE("sgeqpf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    float a[1] = {0.0f};
    int lda = 1;
    int jpvt = 0;
    float tau[1] = {0.0f};
    float work[1] = {0.0f};
    int info = 0;
        sgeqpf_(&m, &n, a, &lda, &jpvt, tau, work, &info);
    ASSERT_TRUE(info == 0, "sgeqpf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgeqpf_basic();
    print_test_summary("sgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
