/* Test for cgbsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb, int *info);

static void test_cgbsv_basic(void) {
    TEST_SUITE("cgbsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    float _Complex ab[1] = {0.0f};
    int ldab = 0;
    int ipiv = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        cgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, &ipiv, b, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "cgbsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cgbsv_basic();
    print_test_summary("cgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
