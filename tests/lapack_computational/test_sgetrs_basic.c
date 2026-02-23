/* Test for sgetrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *A, const int *lda, const int *ipiv, float *B, const int *ldb, int *info);

static void test_sgetrs_basic(void) {
    TEST_SUITE("sgetrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char trans = 'N';
    int n = 0;
    int nrhs = 0;
    float A[1] = {0.0f};
    int lda = 1;
    int ipiv = 0;
    float B[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        sgetrs_(&trans, &n, &nrhs, A, &lda, &ipiv, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "sgetrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_sgetrs_basic();
    print_test_summary("sgetrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
