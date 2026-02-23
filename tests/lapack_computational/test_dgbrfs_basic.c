/* Test for dgbrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);

static void test_dgbrfs_basic(void) {
    TEST_SUITE("dgbrfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 0;
    double ab[1] = {0.0};
    int ldab = 0;
    double afb[1] = {0.0};
    int ldafb = 0;
    int ipiv = 0;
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
        dgbrfs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, &ipiv, b, &ldb, x, &ldx, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "dgbrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgbrfs_basic();
    print_test_summary("dgbrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
