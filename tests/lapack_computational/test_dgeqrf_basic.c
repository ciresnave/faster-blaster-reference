/* Test for dgeqrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

static void test_dgeqrf_basic(void) {
    TEST_SUITE("dgeqrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dgeqrf_(&m, &n, a, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dgeqrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgeqrf_basic();
    print_test_summary("dgeqrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
