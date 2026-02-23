/* Test for dgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgetrf_(int *m, int *n, double *A, int *lda, int *ipiv, int *info);

static void test_dgetrf_basic(void) {
    TEST_SUITE("dgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    int ipiv = 0;
    int info = 0;
        dgetrf_(&m, &n, A, &lda, &ipiv, &info);
    ASSERT_TRUE(info == 0, "dgetrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgetrf_basic();
    print_test_summary("dgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
