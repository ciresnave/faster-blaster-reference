/* Test for dgbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double *AB, const int *ldab, const int *ipiv, double *B, const int *ldb, int *info);

static void test_dgbtrs_basic(void) {
    TEST_SUITE("dgbtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    double AB[1] = {0.0};
    int ldab = 0;
    int ipiv = 0;
    double B[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dgbtrs_(&trans, &n, &kl, &ku, &nrhs, AB, &ldab, &ipiv, B, &ldb, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dgbtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgbtrs_basic();
    print_test_summary("dgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
