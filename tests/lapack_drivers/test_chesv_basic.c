/* Test for chesv_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void chesv_(char *uplo, int *n, int *nrhs, _Complex float *a, int *lda, int *ipiv, _Complex float *b, int *ldb, _Complex float *work, int *lwork, int *info);

static void test_chesv_basic(void) {
    TEST_SUITE("chesv_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float _Complex a[1] = {0.0f};
    int lda = 1;
    int ipiv = 0;
    float _Complex b[1] = {0.0f};
    int ldb = 1;
    float _Complex work[1] = {0.0f};
    int lwork = 1;
    int info = 0;
        chesv_(&uplo, &n, &nrhs, a, &lda, &ipiv, b, &ldb, work, &lwork, &info);
    ASSERT_TRUE(info == 0, "chesv_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_chesv_basic();
    print_test_summary("chesv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
