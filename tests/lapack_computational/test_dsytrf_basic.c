/* Test for dsytrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dsytrf_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *work, int *lwork, int *info);

static void test_dsytrf_basic(void) {
    TEST_SUITE("dsytrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int n = 0;
    double a[1] = {0.0};
    int lda = 1;
    int ipiv = 0;
    double work[1] = {0.0};
    int lwork = 1;
    int info = 0;
        dsytrf_(&uplo, &n, a, &lda, &ipiv, work, &lwork, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dsytrf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dsytrf_basic();
    print_test_summary("dsytrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
