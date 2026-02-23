/* Test for dptrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dptrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const double *ap, const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work, int *info);

static void test_dptrfs_basic(void) {
    TEST_SUITE("dptrfs_ basic");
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
    int info = 0;
        dptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "dptrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dptrfs_basic();
    print_test_summary("dptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
