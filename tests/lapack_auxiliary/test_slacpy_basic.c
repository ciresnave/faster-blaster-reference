/* Test for slacpy_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slacpy_(const char *uplo, const int *m, const int *n, const float *A, const int *lda, float *B, const int *ldb);

static void test_slacpy_basic(void) {
    TEST_SUITE("slacpy_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int m = 0;
    int n = 0;
    float A[1] = {0.0f};
    int lda = 1;
    float B[1] = {0.0f};
    int ldb = 1;
        slacpy_(&uplo, &m, &n, A, &lda, B, &ldb);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slacpy_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slacpy_basic();
    print_test_summary("slacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
