/* Test for sgbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbtrf_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, int *ipiv, int *info);

static void test_sgbtrf_basic(void) {
    TEST_SUITE("sgbtrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int m = 0;
    int n = 0;
    int kl = 1;
    int ku = 1;
    float ab[1] = {0};
    int ldab = 1;
    int ipiv[1] = {0};
    int info = 0;

    sgbtrf_(&m, &n, &kl, &ku, ab, &ldab, ipiv, &info);
    ASSERT_TRUE(info == 0, "sgbtrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbtrf_basic();
    print_test_summary("sgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
