/* Test for dtprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);

static void test_dtprfs_basic(void) {
    TEST_SUITE("dtprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 0;
    double ap[1] = {0.0};
    double b[1] = {0.0};
    int ldb = 1;
    double x[1] = {0.0};
    int ldx = 1;
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int info = 0;
        dtprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "dtprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtprfs_basic();
    print_test_summary("dtprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
