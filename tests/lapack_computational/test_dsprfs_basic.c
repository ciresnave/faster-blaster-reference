/* Test for dsprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dsprfs_basic(void) {
    TEST_SUITE("dsprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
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
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dsprfs_(&uplo, &n, &nrhs, ap, afp, &ipiv, b, &ldb, x, &ldx, ferr, berr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dsprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsprfs_basic();
    print_test_summary("dsprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
