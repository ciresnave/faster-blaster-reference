/* Test for cpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void cpotrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *A, const int *lda, float _Complex *B, const int *ldb, int *info);

static void test_cpotrs_basic(void) {
    TEST_SUITE("cpotrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    int lda = 1;
    int ldb = 1;
    int info = 0;
        cpotrs_(&uplo, &n, &nrhs, NULL, &lda, NULL, &ldb, &info);
    ASSERT_TRUE(info == 0, "cpotrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_cpotrs_basic();
    print_test_summary("cpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
