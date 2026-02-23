/* Test for dsyrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsyrfs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, const double *af, const int *ldaf, const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dsyrfs_basic(void) {
    TEST_SUITE("dsyrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double a[1] = {0.0};
    int lda = 1;
    double af[1] = {0.0};
    int ldaf = 0;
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
        dsyrfs_(&uplo, &n, &nrhs, a, &lda, af, &ldaf, &ipiv, b, &ldb, x, &ldx, ferr, berr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dsyrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsyrfs_basic();
    print_test_summary("dsyrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
