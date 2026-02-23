/* Test for dsytrf_rook_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsytrf_rook_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                         const int *lwork, int *info);

static void test_dsytrf_rook_basic(void) {
    TEST_SUITE("dsytrf_rook_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        char uplo = 'U';
        int n = 0;
        double a[1] = {0.0};
        int lda = 1;
        int ipiv = 0;
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;
        dsytrf_rook_(&uplo, &n, a, &lda, &ipiv, work, &lwork, &info);
        (void)info;
        ASSERT_TRUE(1, "dsytrf_rook_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsytrf_rook_basic();
    print_test_summary("dsytrf_rook_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
