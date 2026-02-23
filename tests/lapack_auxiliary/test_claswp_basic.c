/* Test for claswp_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);

static void test_claswp_basic(void) {
    TEST_SUITE("claswp_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int k1 = 0;
    int k2 = 0;
    int ipiv = 0;
    int incx = 0;
        claswp_(&n, a, &lda, &k1, &k2, &ipiv, &incx);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "claswp_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_claswp_basic();
    print_test_summary("claswp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
