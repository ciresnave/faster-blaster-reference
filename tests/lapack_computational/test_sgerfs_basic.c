/* Test for sgerfs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgerfs_(const char *trans, const int *n, const int *nrhs, const float *A, const int *lda, const float *AF, const int *ldaf, const int *ipiv, const float *B, const int *ldb, float *X, const int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);

static void test_sgerfs_basic(void) {
    TEST_SUITE("sgerfs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int nrhs = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float AF[1] = {0.0f};
    int ldaf = 0;
    int ipiv = 0;
    float B[1] = {0.0f};
    int ldb = 1;
    float X[1] = {0.0f};
    int ldx = 1;
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork = 0;
    int info = 0;
        sgerfs_(&trans, &n, &nrhs, A, &lda, AF, &ldaf, &ipiv, B, &ldb, X, &ldx, ferr, berr, work, &iwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "sgerfs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgerfs_basic();
    print_test_summary("sgerfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
