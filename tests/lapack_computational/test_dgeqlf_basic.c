/* Test for dgeqlf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgeqlf_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgeqlf_basic(void) {
    TEST_SUITE("dgeqlf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dgeqlf_(&m, &n, A, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dgeqlf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgeqlf_basic();
    print_test_summary("dgeqlf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
