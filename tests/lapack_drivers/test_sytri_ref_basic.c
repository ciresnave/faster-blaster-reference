/* Test for ssytri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssytri_(char *uplo, int *n, float *a, int *lda, const int *ipiv, float *work, int *info);

static void test_ssytri_basic(void) {
    TEST_SUITE("ssytri_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    float a[1] = {0};
    int lda = 1;
    int ipiv = 0;
    float work[1] = {0};
    int info = 0;

    ssytri_(&uplo, &n, a, &lda, &ipiv, work, &info);
    ASSERT_TRUE(info == 0, "ssytri_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssytri_basic();
    print_test_summary("ssytri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
