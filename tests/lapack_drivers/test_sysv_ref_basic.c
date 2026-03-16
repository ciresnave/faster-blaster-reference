/* Test for ssysv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssysv_(char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work, int *lwork, int *info);

static void test_ssysv_basic(void) {
    TEST_SUITE("ssysv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float a[1] = {0};
    int lda = 1;
    int ipiv[1] = {0};
    float b[1] = {0};
    int ldb = 1;
    float work[1] = {0};
    int lwork = 1;
    int info = 0;

    ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "ssysv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssysv_basic();
    print_test_summary("ssysv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
