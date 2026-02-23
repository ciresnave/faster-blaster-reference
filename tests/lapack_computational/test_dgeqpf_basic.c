/* Test for dgeqpf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgeqpf_(const int *m, const int *n, double *a, const int *lda, int *jpvt, double *tau, double *work, int *info);

static void test_dgeqpf_basic(void) {
    TEST_SUITE("dgeqpf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    int jpvt = 0;
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int info = 0;
        dgeqpf_(&m, &n, a, &lda, &jpvt, tau, work, &info);
    ASSERT_TRUE(info == 0, "dgeqpf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgeqpf_basic();
    print_test_summary("dgeqpf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
