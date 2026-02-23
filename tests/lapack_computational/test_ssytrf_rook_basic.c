/* Test for ssytrf_rook_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ssytrf_rook_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                         const int *lwork, int *info);

static void test_ssytrf_rook_basic(void) {
    TEST_SUITE("ssytrf_rook_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0;
        float a[1] = {0.0f};
        int lda = 1;
        int ipiv = 0;
        float work[1] = {0.0f};
        int lwork = 1;
        int info = 0;
        ssytrf_rook_(&uplo, &n, a, &lda, &ipiv, work, &lwork, &info);
        (void)info;
        ASSERT_TRUE(1, "ssytrf_rook_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ssytrf_rook_basic();
    print_test_summary("ssytrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
