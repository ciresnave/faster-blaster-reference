/* Test for stprfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void stprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);

static void test_stprfs_basic(void) {
    TEST_SUITE("stprfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 0;
    float ap[1] = {0.0f};
    float b[1] = {0.0f};
    int ldb = 1;
    float x[1] = {0.0f};
    int ldx = 1;
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int lwork = 1;
    int iwork = 0;
    int info = 0;
        stprfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &lwork, &iwork, &info);
    ASSERT_TRUE(info == 0, "stprfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_stprfs_basic();
    print_test_summary("stprfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
