/* Test for sspsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sspsvx_basic(void) {
    TEST_SUITE("sspsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float ap[1] = {0.0f};
    float afp[1] = {0.0f};
    int ipiv = 0;
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 1;
    float rcond[1] = {0.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        sspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &ipiv, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "sspsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sspsvx_basic();
    print_test_summary("sspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
