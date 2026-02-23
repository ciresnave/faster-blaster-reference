/* Test for zlaswp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void test_zlaswp_basic(void) {
    TEST_SUITE("zlaswp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    double _Complex a[1] = {0.0};
    int lda = 1;
    int k1 = 0;
    int k2 = 0;
    int ipiv = 0;
    int incx = 0;
        zlaswp_(&n, a, &lda, &k1, &k2, &ipiv, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlaswp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlaswp_basic();
    print_test_summary("zlaswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
