/* Test for slaswp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv, const int *incx);

static void test_slaswp_basic(void) {
    TEST_SUITE("slaswp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    int k1 = 0;
    int k2 = 0;
    int ipiv = 0;
    int incx = 0;
        slaswp_(&n, A, &lda, &k1, &k2, &ipiv, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slaswp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slaswp_basic();
    print_test_summary("slaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
