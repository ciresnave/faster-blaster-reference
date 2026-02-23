/* Test for spotrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *A, const int *lda, float *B, const int *ldb, int *info);

static void test_spotrs_basic(void) {
    TEST_SUITE("spotrs_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    int nrhs = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float B[1] = {0.0f};
    int ldb = 1;
    int info = 0;
        spotrs_(&uplo, &n, &nrhs, A, &lda, B, &ldb, &info);
    ASSERT_TRUE(info == 0, "spotrs_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_spotrs_basic();
    print_test_summary("spotrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
