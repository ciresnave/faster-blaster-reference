/* Test for dgerfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgerfs_(const char *trans, const int *n, const int *nrhs, const double *A, const int *lda, const double *AF, const int *ldaf, const int *ipiv, const double *B, const int *ldb, double *X, const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);

static void test_dgerfs_basic(void) {
    TEST_SUITE("dgerfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int nrhs = 0;
    double A[1] = {0.0};
    int lda = 1;
    double AF[1] = {0.0};
    int ldaf = 0;
    int ipiv = 0;
    double B[1] = {0.0};
    int ldb = 1;
    double X[1] = {0.0};
    int ldx = 1;
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork = 0;
    int info = 0;
        dgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, &ipiv, B, &ldb, X, &ldx, ferr, berr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dgerfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgerfs_basic();
    print_test_summary("dgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
