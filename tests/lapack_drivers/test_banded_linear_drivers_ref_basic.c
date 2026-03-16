/* Test for sgbsv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);

static void test_sgbsv_basic(void) {
    TEST_SUITE("sgbsv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int n = 0;
    int kl = 1;
    int ku = 1;
    int nrhs = 0;
    float ab[1] = {0};
    int ldab = 1;
    int ipiv[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    int info = 0;

    sgbsv_(&n, &kl, &ku, &nrhs, ab, &ldab, ipiv, b, &ldb, &info);
    ASSERT_TRUE(info == 0, "sgbsv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbsv_basic();
    print_test_summary("sgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
