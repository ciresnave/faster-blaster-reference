/* Test for dlaswp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlaswp_(const int *n, double *A, const int *lda, const int *k1, const int *k2, const int *ipiv, const int *incx);

static void test_dlaswp_basic(void) {
    TEST_SUITE("dlaswp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    int k1 = 0;
    int k2 = 0;
    int ipiv = 0;
    int incx = 0;
        dlaswp_(&n, A, &lda, &k1, &k2, &ipiv, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlaswp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlaswp_basic();
    print_test_summary("dlaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
