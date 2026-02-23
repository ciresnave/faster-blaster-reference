/* Test for sptrfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sptrfs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs, const float *ap, const float *b, const int *ldb, float *x, const int *ldx, float *ferr, float *berr, float *work, int *info);

static void test_sptrfs_basic(void) {
    TEST_SUITE("sptrfs_ basic");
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
    int info = 0;
        sptrfs_(&uplo, &trans, &diag, &n, &nrhs, ap, b, &ldb, x, &ldx, ferr, berr, work, &info);
    ASSERT_TRUE(info == 0, "sptrfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sptrfs_basic();
    print_test_summary("sptrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
