/* Test for sgbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);

static void test_sgbrfs_basic(void) {
    TEST_SUITE("sgbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    float ab[1] = {0.0f};
    int ldab = 0;
    float afb[1] = {0.0f};
    int ldafb = 0;
    int ipiv = 0;
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 1;
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int info = 0;
        sgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, &ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "sgbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbrfs_basic();
    print_test_summary("sgbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
