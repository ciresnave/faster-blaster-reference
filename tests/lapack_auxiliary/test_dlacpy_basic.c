/* Test for dlacpy_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlacpy_(const char *uplo, const int *m, const int *n, const double *A, const int *lda, double *B, const int *ldb);

static void test_dlacpy_basic(void) {
    TEST_SUITE("dlacpy_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    char uplo = 'N';
    int m = 0;
    int n = 0;
    double A[1] = {0.0};
    int lda = 1;
    double B[1] = {0.0};
    int ldb = 1;
        dlacpy_(&uplo, &m, &n, A, &lda, B, &ldb);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlacpy_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlacpy_basic();
    print_test_summary("dlacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
