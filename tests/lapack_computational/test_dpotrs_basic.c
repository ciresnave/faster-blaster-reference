/* Test for dpotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *A, const int *lda, double *B, const int *ldb, int *info);

static void test_dpotrs_basic(void) {
    TEST_SUITE("dpotrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    double A[1] = {0.0};
    int lda = 1;
    double B[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dpotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "dpotrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dpotrs_basic();
    print_test_summary("dpotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
