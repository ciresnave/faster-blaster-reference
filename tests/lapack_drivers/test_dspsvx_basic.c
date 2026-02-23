/* Test for dspsvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dspsvx_basic(void) {
    TEST_SUITE("dspsvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double ap[1] = {0.0};
    double afp[1] = {0.0};
    int ipiv = 0;
    double b[1] = {0.0};
    int ldb = 1;
    double x[1] = {0.0};
    int ldx = 1;
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, &ipiv, b, &ldb, x, &ldx, rcond, ferr, berr, work, &iwork, &info);
    ASSERT_TRUE(info == 0, "dspsvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dspsvx_basic();
    print_test_summary("dspsvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
