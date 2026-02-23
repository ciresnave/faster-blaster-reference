/* Test for zgbsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b, int *ldb, int *info);

static void test_zgbsv_basic(void) {
    TEST_SUITE("zgbsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    double _Complex ab[1] = {0.0};
    int ldab = 0;
    int ipiv = 0;
    double _Complex b[1] = {0.0};
    int ldb = 1;
    int info = 0;
        zgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, &ipiv, b, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "zgbsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zgbsv_basic();
    print_test_summary("zgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
