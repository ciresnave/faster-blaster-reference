/* Test for dorgql_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dorgql_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work, const int *lwork, int *info);

static void test_dorgql_basic(void) {
    TEST_SUITE("dorgql_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int k = 0;
    double A[1] = {0.0};
    int lda = 1;
    double tau[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dorgql_(&m, &n, &k, A, &lda, tau, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "dorgql_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dorgql_basic();
    print_test_summary("dorgql_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
