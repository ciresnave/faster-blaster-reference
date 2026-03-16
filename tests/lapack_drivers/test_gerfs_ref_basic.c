/* Test for sgerfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgerfs_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgerfs_basic(void) {
    TEST_SUITE("sgerfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int nrhs = 0;
    float a[1] = {0};
    int lda = 1;
    float af[1] = {0};
    int ldaf = 1;
    int ipiv[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    float x[1] = {0};
    int ldx = 1;
    float ferr[1] = {0};
    float berr[1] = {0};
    float work[1] = {0};
    int iwork[1] = {0};
    int info = 0;

    sgerfs_(&trans, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, &info);
    ASSERT_TRUE(info == 0, "sgerfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgerfs_basic();
    print_test_summary("sgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
