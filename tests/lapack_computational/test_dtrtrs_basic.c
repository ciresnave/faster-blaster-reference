/* Test for dtrtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtrtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *A, int *lda, double *B, int *ldb, int *info);

static void test_dtrtrs_basic(void) {
    TEST_SUITE("dtrtrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    char trans = 'N';
    char diag = 'N';
    int n = 0;
    int nrhs = 0;
    double A[1] = {0.0};
    int lda = 1;
    double B[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dtrtrs_(&uplo, &trans, &diag, &n, &nrhs, A, &lda, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "dtrtrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtrtrs_basic();
    print_test_summary("dtrtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
