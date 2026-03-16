/* Test for sgbsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgbsvx_basic(void) {
    TEST_SUITE("sgbsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    char trans = 'N';
    int n = 0;
    int kl = 1;
    int ku = 1;
    int nrhs = 0;
    float ab[1] = {0};
    int ldab = 1;
    float afb[1] = {0};
    int ldafb = 1;
    int ipiv[1] = {0};
    char equed = 'N';
    float r_vec[1] = {0};
    float c_vec[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    float x[1] = {0};
    int ldx = 1;
    float rcond[1] = {0};
    float ferr[1] = {0};
    float berr[1] = {0};
    float work[1] = {0};
    int iwork[1] = {0};
    int info = 0;

    sgbsvx_(&fact, &trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv, &equed, r_vec, c_vec, b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, &info);
    ASSERT_TRUE(info == 0, "sgbsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgbsvx_basic();
    print_test_summary("sgbsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
