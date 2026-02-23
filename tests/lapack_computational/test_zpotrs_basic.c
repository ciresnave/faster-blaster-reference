/* Test for zpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zpotrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *A, const int *lda, double _Complex *B, const int *ldb, int *info);

static void test_zpotrs_basic(void) {
    TEST_SUITE("zpotrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    int lda = 1;
    int ldb = 1;
    int info = 0;
        zpotrs_(&uplo, &n, &nrhs, NULL, &lda, NULL, &ldb, &info);
    ASSERT_TRUE(info == 0, "zpotrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zpotrs_basic();
    print_test_summary("zpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
