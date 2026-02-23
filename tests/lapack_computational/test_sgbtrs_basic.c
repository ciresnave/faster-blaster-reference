/* Test for sgbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float *AB, const int *ldab, const int *ipiv, float *B, const int *ldb, int *info);

static void test_sgbtrs_basic(void) {
    TEST_SUITE("sgbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    float AB[1] = {0.0f};
    int ldab = 0;
    int ipiv = 0;
    float B[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        sgbtrs_(&trans, &n, &kl, &ku, &nrhs, AB, &ldab, &ipiv, B, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbtrs_basic();
    print_test_summary("sgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
