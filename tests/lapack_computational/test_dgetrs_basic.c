/* Test for dgetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *A, const int *lda, const int *ipiv, double *B, const int *ldb, int *info);

static void test_dgetrs_basic(void) {
    TEST_SUITE("dgetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int nrhs = 0;
    double A[1] = {0.0};
    int lda = 1;
    int ipiv = 0;
    double B[1] = {0.0};
    int ldb = 1;
    int info = 0;
        dgetrs_(&trans, &n, &nrhs, A, &lda, &ipiv, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "dgetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dgetrs_basic();
    print_test_summary("dgetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
