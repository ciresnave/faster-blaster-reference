/* Test for dsysvx_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);

static void test_dsysvx_basic(void) {
    TEST_SUITE("dsysvx_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char fact = 'N';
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
    double rcond[1] = {0.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int lwork = 1;
    int iwork = 0;
    int info = 0;
        dsysvx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, &ipiv, b, &ldb, x, &ldx, rcond, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "dsysvx_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsysvx_basic();
    print_test_summary("dsysvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
